"""Resume source-geometry benchmarks with persistent workers and phase watchdogs.

Run one method at a time for latency measurements. Raw results remain outside Git.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import multiprocessing as mp
import os
import platform
import shutil
import signal
import sqlite3
import subprocess
import tempfile
import time
import zlib
from contextlib import suppress
from dataclasses import replace
from multiprocessing.connection import wait
from pathlib import Path

from benchmarks.dataset_xyz_benchmark import spin_pairs
from benchmarks.dataset_xyz_benchmark.comparison import (
    compare_output,
    comparison_policy,
    molgr_output_options,
    native_reference,
)
from benchmarks.dataset_xyz_benchmark.prepare import SCHEMA_VERSION, file_hash
from benchmarks.dataset_xyz_benchmark.ranked import RANKED_METHOD_IDS, RankedAttempt, generate
from benchmarks.environment import THREAD_VARIABLES, runtime_environment, worker_cpus

# Must precede MolGR/Open Babel native imports; see this registry's import guard.
from benchmarks.smiles_xyz_benchmark.methods import METHOD_IDS, get_method_registry


DATASET_METHOD_IDS = (*METHOD_IDS, "xyz2mol_tm_local", "tmc_lewisgen")
ROOT = Path(__file__).resolve().parents[2]
INPUT_TIMEOUT_SECONDS = 120
# Mirrors xyz2mol_tmc.TRANSITION_METALS. Route from XYZ elements before importing the upstream implementation.
# fmt: off
_XYZ2MOL_TMC_ELEMENTS = frozenset({
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
})
# fmt: on


def xyz2mol_entry(xyz: str) -> str:
    """Choose the upstream entry from the XYZ atom list before timing reconstruction."""
    for row in xyz.splitlines()[2:]:
        fields = row.split(maxsplit=1)
        if fields and fields[0] in _XYZ2MOL_TMC_ELEMENTS:
            return "xyz2mol_tm"
    return "xyz2mol_tm_local"


def reconstruction_input(xyz, charge, multiplicity):
    """Adapters receive geometry and source electronic state, never reference data."""
    return {
        "xyz_block": xyz,
        "total_charge": charge,
        "total_radical_electrons": multiplicity - 1,
    }


def metal_labels(graph):
    """Read the Top-1 formal charge and explicitly supplied metal spin label."""
    if graph is None:
        return {}
    centers = [a for a in graph.GetAtoms() if a.GetSymbol() in _XYZ2MOL_TMC_ELEMENTS]
    if len(centers) != 1:
        return {}
    center = centers[0]
    labels = {"metal_charge": center.GetFormalCharge()}
    name = "MOLGR_METAL_UNPAIRED_ELECTRONS"
    if center.HasProp(name):
        with suppress(ValueError, RuntimeError, OverflowError):
            count = int(center.GetProp(name))
            if count >= 0:
                labels["metal_radicals"] = count
    return labels


def worker(conn, cpu, source, method_id, log, policy, timeout, scratch, top_k=None):
    tempfile.tempdir = scratch
    os.sched_setaffinity(0, {cpu})
    with open(log, "a", buffering=1) as stream, sqlite3.connect(
        f"{Path(source).resolve().as_uri()}?mode=ro", uri=True
    ) as db:
        os.dup2(stream.fileno(), 1)
        os.dup2(stream.fileno(), 2)
        from rdkit import Chem, RDLogger

        from benchmarks.smiles_xyz_benchmark.methods.base import MethodRunOutput
        from molgr.config import CONFIG

        RDLogger.DisableLog("rdApp.*")
        CONFIG.cpp_backend.max_threads = 1
        CONFIG.cpp_backend.target_bucket_parallel_max_threads = 1
        entries = (method_id, "xyz2mol_tm_local") if method_id == "xyz2mol_tm" else (method_id,)
        methods = {method.method_id: method for method in get_method_registry(entries)}
        if method_id in ("molgr_cpp", "molgr_fallback"):
            methods[method_id] = replace(methods[method_id], **molgr_output_options(policy))
        methane = (
            "5\nCH4\nC 0 0 0\nH .63 .63 .63\nH -.63 -.63 .63\nH -.63 .63 -.63\nH .63 -.63 -.63\n"
        )
        if top_k and method_id in ("molgr_cpp", "molgr_fallback"):
            CONFIG.interface.require_smiles_roundtrip = False
        for method in methods.values():
            warmup = reconstruction_input(methane, 0, 1)
            if top_k:
                if not list(method.iter_candidates(warmup, top_k=top_k)):
                    raise RuntimeError(f"{method_id} failed ranked warmup")
            else:
                with suppress(Exception):
                    method.run(warmup)
        signal.signal(signal.SIGALRM, signal.SIG_DFL)
        conn.send(("ready", None))
        scoring_options = {k: v for k, v in policy.items() if k != "comparison_timeout_seconds"}
        spin_diagnostics = (
            json.loads(
                db.execute("SELECT value FROM metadata WHERE key='provenance'").fetchone()[0]
            ).get("dataset")
            in spin_pairs.SECTIONS
        )
        reference_id = None
        while True:
            case_id = conn.recv()
            if case_id is None:
                return
            if isinstance(case_id, tuple):
                signal.setitimer(signal.ITIMER_REAL, policy["comparison_timeout_seconds"])
                score_id, binary = case_id
                if score_id != reference_id:
                    native, digest = db.execute(
                        "SELECT reference_native,reference_sha256 FROM cases WHERE id=?",
                        (score_id,),
                    ).fetchone()
                    reference = {
                        "reference_status": "valid",
                        "ground_truth_rdmol": native_reference(native, digest),
                    }
                    reference_id = score_id
                output = MethodRunOutput(status="ok", rdkit_mol=Chem.Mol(binary))
                score = compare_output(reference, output, **scoring_options)
                signal.setitimer(signal.ITIMER_REAL, 0)
                conn.send(("scored", score))
                continue
            row = db.execute(
                "SELECT xyz,charge,multiplicity,reference_native,reference_sha256,reference_status FROM cases WHERE id=?",
                (case_id,),
            ).fetchone()
            xyz, charge, multiplicity, native, digest, reference_status = row
            case = reconstruction_input(zlib.decompress(xyz).decode(), charge, multiplicity)
            entry = xyz2mol_entry(case["xyz_block"]) if method_id == "xyz2mol_tm" else method_id
            method = methods[entry]
            if top_k:
                generate(conn, method, case, top_k, timeout)
                continue
            conn.send(("method", None))
            signal.setitimer(signal.ITIMER_REAL, timeout)
            started = time.perf_counter()
            output = None
            try:
                output = method.run(dict(case))
                record = {
                    "status": output.status,
                    "error": output.error,
                    "predicted_smiles": output.predicted_smiles,
                    "graph_returned": output.rdkit_mol is not None,
                }
                if output.diagnostics is not None:
                    record["diagnostics"] = output.diagnostics
            except Exception as exc:
                record = {"status": "error", "error": repr(exc)}
            finally:
                elapsed = time.perf_counter() - started
                signal.setitimer(signal.ITIMER_REAL, 0)
            if elapsed >= timeout:
                conn.send(
                    (
                        "result",
                        {
                            "status": "timeout",
                            "method_ms": timeout * 1000,
                            "decision": None,
                            "interrupted_phase": "method",
                        },
                    )
                )
                continue
            record.update(method_ms=elapsed * 1000, decision=None)
            if spin_diagnostics and record.get("graph_returned"):
                record.update(metal_labels(output.rdkit_mol))
            if method_id == "xyz2mol_tm":
                record["upstream_entry"] = entry
            if reference_status != "valid":
                conn.send(("result", record))
                continue
            conn.send(("comparison", record))
            # The reference graph is never passed to the reconstruction adapter.
            reference = {
                "reference_status": reference_status,
                "ground_truth_rdmol": native_reference(native, digest),
            }
            record.update(
                compare_output(
                    reference,
                    output,
                    **scoring_options,
                )
            )
            conn.send(("result", record))


def run(source, out, method, workers, timeout=30.0, comparison_timeout=None, *, top_k=None):
    if not hasattr(os, "sched_setaffinity"):
        raise ValueError("Latency harness requires Linux CPU affinity")
    if workers < 1 or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("Worker count and timeouts must be positive")
    if method not in DATASET_METHOD_IDS:
        raise ValueError(f"Unknown method: {method}")
    if top_k is not None:
        if type(top_k) is not int or top_k < 1:
            raise ValueError("top_k must be a positive integer")
        if method not in RANKED_METHOD_IDS:
            raise ValueError(f"{method} only supports the single-graph benchmark")
    out.mkdir(parents=True, exist_ok=True)
    source = source.resolve()
    cpus = worker_cpus(workers)
    with sqlite3.connect(f"{Path(source).resolve().as_uri()}?mode=ro", uri=True) as db:
        source_provenance = json.loads(
            db.execute("SELECT value FROM metadata WHERE key='provenance'").fetchone()[0]
        )
    if source_provenance.get("schema") != SCHEMA_VERSION:
        raise ValueError(
            "Case store schema is obsolete; prepare it again to retain native references"
        )
    policy = comparison_policy(source_provenance, comparison_timeout)
    comparison_timeout = policy["comparison_timeout_seconds"]
    phase_limits = {
        "startup": 120,
        "input": INPUT_TIMEOUT_SECONDS,
        "method": timeout + 1,
        "comparison": comparison_timeout,
    }
    if not source_provenance["complete"]:
        raise ValueError("Case preparation was interrupted; refusing incomplete input")
    packages = {}
    for name in (
        "molgr",
        "rdkit",
        "openbabel",
        "cell2mol",
        "xyzgraph",
        "numpy",
        "scipy",
        "xyz2mol-tm",
        "yarp",
    ):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    code = sorted((ROOT / "benchmarks").rglob("*.py")) + sorted((ROOT / "src").rglob("*.py"))
    import molgr._core.pipeline as native

    for name in THREAD_VARIABLES:
        os.environ[name] = "1"
    provenance = {
        "environment": runtime_environment(),
        "requested_workers": workers,
        "schema": SCHEMA_VERSION,
        "source": source_provenance,
        "case_store_sha256": file_hash(source),
        "method": method,
        "packages": packages,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cpus": cpus,
        "max_threads": 1,
        "timeout_seconds": timeout,
        "comparison_timeout_seconds": comparison_timeout,
        "comparison_policy": policy,
        "code_sha256": hashlib.sha256("".join(file_hash(p) for p in code).encode()).hexdigest(),
        "native_binary_sha256": file_hash(Path(native.__file__)),
        "timing": "wall time of adapter.run; excludes reference parsing/matching, input reading, startup and warmup",
    }
    if method in ("molgr_cpp", "molgr_fallback"):
        provenance["molgr_output_options"] = molgr_output_options(policy)
    if top_k is not None:
        provenance["top_k"] = top_k
        provenance["timing"] = (
            "Elapsed candidate generation including RDKit materialization; excludes reference "
            "comparison, input, startup and warmup. ARC includes prefix delivery."
        )
        provenance["python_hash_seed"] = os.environ.get("PYTHONHASHSEED")
        if method.startswith("molgr_"):
            provenance["molgr_output_options"]["require_smiles_roundtrip"] = False
    if method == "cell2mol_v2":
        from benchmarks.smiles_xyz_benchmark.methods.cell2mol_v2 import (
            provenance as cell2mol_provenance,
        )

        provenance["cell2mol"] = cell2mol_provenance()
    if method == "tmc_lewisgen":
        from benchmarks.smiles_xyz_benchmark.methods.tmc_lewisgen import (
            provenance as tmc_provenance,
        )

        provenance["tmc_lewisgen"] = tmc_provenance()
    if method == "yarp":
        get_method_registry((method,))
        import yarp

        root = Path(yarp.__file__).resolve().parent
        sources = {str(p.relative_to(root)): file_hash(p) for p in sorted(root.rglob("*.py"))}
        provenance["yarp_source_sha256"] = hashlib.sha256(json.dumps(sources).encode()).hexdigest()
    if method == "arc_perceive":
        # Load compiled dependencies before creating a results cache. A broken
        # installation is a run setup error, not a failure on every molecule.
        get_method_registry((method,))
        from arc.species import perceive

        arc_source = Path(perceive.__file__).resolve()
        provenance["arc_perceive_sha256"] = file_hash(arc_source)
        if top_k:
            from arc.molecule import resonance

            provenance["arc_resonance_sha256"] = file_hash(Path(resonance.__file__))
        arc_root = arc_source.parents[2]
        if (arc_root / "ARC_REVISION").is_file():
            provenance["arc_revision"] = (arc_root / "ARC_REVISION").read_text().strip()
        elif (arc_root / ".git").exists():
            provenance["arc_revision"] = subprocess.check_output(
                ["git", "-C", str(arc_root), "rev-parse", "HEAD"], text=True
            ).strip()
    provenance_path = out / f"{method}-provenance.json"
    result_path = out / f"{method}.sqlite"
    if result_path.exists() and not provenance_path.exists():
        raise ValueError("Cache provenance is missing; choose a new output directory")
    if provenance_path.exists() and json.loads(provenance_path.read_text()) != provenance:
        raise ValueError("Cache provenance differs; choose a new output directory")
    provenance_path.write_text(json.dumps(provenance, indent=2) + "\n")
    results = sqlite3.connect(result_path, uri=True)
    ranked_columns = ", first_hit INTEGER, candidate_count INTEGER NOT NULL" if top_k else ""
    results.execute(
        "CREATE TABLE IF NOT EXISTS results (case_id INTEGER PRIMARY KEY, method_ms REAL, "
        f"status TEXT, decision TEXT, detail BLOB{ranked_columns})"
    )
    results.execute("ATTACH DATABASE ? AS inputs", (f"{Path(source).resolve().as_uri()}?mode=ro",))
    # Some sources have complete XYZ/Q/M but only a subset of auditable graphs.
    # These rows measure graph delivery only. Never schedule a reference comparison.
    coverage_only = set()
    if source_provenance.get("measure_unresolved"):
        coverage_only = {
            i
            for (i,) in results.execute(
                "SELECT id FROM inputs.cases WHERE reference_status='unresolved'"
            )
        }
    extra_status = "unresolved" if coverage_only else "valid"
    # Keyset pagination avoids retaining millions of pending cases in memory.
    cursor_id = 0
    pending = iter(())
    undelivered = []
    awaiting_score = []

    def next_case():
        nonlocal cursor_id, pending
        if undelivered:
            return undelivered.pop()
        try:
            return next(pending)
        except StopIteration:
            rows = results.execute(
                "SELECT c.id FROM inputs.cases c LEFT JOIN results r ON r.case_id=c.id WHERE c.id>? AND r.case_id IS NULL AND c.multiplicity IS NOT NULL AND c.reference_status IN ('valid',?) ORDER BY c.id LIMIT 1000",
                (cursor_id, extra_status),
            ).fetchall()
            if not rows:
                return None
            cursor_id = rows[-1][0]
            pending = iter(r[0] for r in rows)
            return next(pending)

    os.environ["MPLCONFIGDIR"] = str(out.resolve() / "matplotlib-cache")
    ctx = mp.get_context("spawn")
    active = {}
    to_launch = list(cpus)
    failed_starts = dict.fromkeys(cpus, 0)
    completed = 0
    started = last_report = time.monotonic()

    scratch = tempfile.TemporaryDirectory(prefix="molgr-workers-")

    def launch(cpu):
        directory = Path(scratch.name) / str(cpu)
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir()
        parent, child = ctx.Pipe()
        process = ctx.Process(
            target=worker,
            args=(
                child,
                cpu,
                str(source),
                method,
                str(out / f"{method}-worker-{cpu}.log"),
                policy,
                timeout,
                str(directory),
                *((top_k,) if top_k is not None else ()),
            ),
        )
        try:
            process.start()
        except OSError:
            parent.close()
            raise
        finally:
            child.close()
        active[parent] = {
            "process": process,
            "cpu": cpu,
            "phase": "startup",
            "since": time.monotonic(),
            "case_id": None,
            "record": None,
        }

    def retire_worker(conn):
        process = active.pop(conn)["process"]
        if process.is_alive():
            process.kill()
        process.join()
        conn.close()

    def retry_start(cpu, reason):
        failed_starts[cpu] += 1
        print(f"CPU {cpu}: worker unavailable ({failed_starts[cpu]}/5): {reason}", flush=True)
        if failed_starts[cpu] < 5:
            to_launch.append(cpu)
        else:
            print(f"CPU {cpu}: disabling worker slot for this run", flush=True)

    def dispatch(conn, state):
        attempt = awaiting_score.pop() if awaiting_score else None
        case_id = attempt.case_id if attempt else next_case()
        if case_id is None:
            with suppress(BrokenPipeError, ConnectionResetError):
                conn.send(None)
            state["process"].join(5)
            retire_worker(conn)
            return
        cpu = state["cpu"]
        try:
            request = (case_id, attempt.graphs[len(attempt.decisions)]) if attempt else case_id
            conn.send(request)
        except (BrokenPipeError, ConnectionResetError) as exc:
            if attempt:
                awaiting_score.append(attempt)
            else:
                undelivered.append(case_id)
            retire_worker(conn)
            print(f"CPU {cpu}: requeuing undelivered case {case_id}: {exc}", flush=True)
            to_launch.append(cpu)
            return
        state.update(
            case_id=case_id,
            phase="comparison" if attempt else "input",
            since=time.monotonic(),
            record=None,
            attempt=attempt or (RankedAttempt(case_id) if top_k else None),
        )

    def save(case_id, record):
        nonlocal completed
        # Keep exact timings/statuses; compress diagnostic strings and output graphs.
        detail = zlib.compress(json.dumps(record).encode())
        values = (
            case_id,
            record.get("method_ms"),
            record["status"],
            record.get("decision"),
            detail,
        )
        if top_k:
            results.execute(
                "INSERT INTO results VALUES (?,?,?,?,?,?,?)",
                (*values, record["first_hit"], record["candidate_count"]),
            )
        else:
            results.execute("INSERT INTO results VALUES (?,?,?,?,?)", values)
        completed += 1
        if completed % 100 == 0:
            results.commit()

    def advance(attempt):
        if attempt.needs_score and attempt.case_id not in coverage_only:
            awaiting_score.append(attempt)
        else:
            record = attempt.record()
            if source_provenance.get("dataset") in spin_pairs.SECTIONS and attempt.graphs:
                from rdkit import Chem

                record.update(metal_labels(Chem.Mol(attempt.graphs[0])))
            save(attempt.case_id, record)

    try:
        while active or to_launch:
            starting, to_launch = to_launch, []
            for cpu in starting:
                try:
                    launch(cpu)
                except OSError as exc:
                    retry_start(cpu, exc)
            if not active:
                continue
            for conn in wait(list(active), timeout=0.05):
                state = active[conn]
                try:
                    phase, record = conn.recv()
                except (EOFError, ConnectionResetError):
                    state["pipe_closed"] = True
                    continue
                if phase == "ready":
                    failed_starts[state["cpu"]] = 0
                    dispatch(conn, state)
                elif phase == "generating":
                    state.update(phase="method", since=record)
                elif phase == "candidate":
                    if time.monotonic() <= state["since"] + timeout:
                        state["attempt"].graphs.append(record)
                elif phase == "generated":
                    attempt = state["attempt"]
                    attempt.status, attempt.method_ms, attempt.error, graphs = record
                    if method == "arc_perceive":
                        delivery_ms = (time.monotonic() - state["since"]) * 1000
                        if delivery_ms >= timeout * 1000:
                            attempt.status = "timeout"
                        attempt.method_ms = min(delivery_ms, timeout * 1000)
                    if attempt.status == "timeout":
                        attempt.interrupted_phase = "method"
                    attempt.graphs.extend(graphs)
                    advance(attempt)
                    dispatch(conn, state)
                elif phase == "scored":
                    attempt = state["attempt"]
                    attempt.decisions.append(record)
                    advance(attempt)
                    dispatch(conn, state)
                elif phase == "result":
                    save(state["case_id"], record)
                    dispatch(conn, state)
                else:
                    state.update(phase=phase, record=record, since=time.monotonic())
            now = time.monotonic()
            for conn, state in list(active.items()):
                phase = state["phase"]
                limit = phase_limits[phase]
                dead = not state["process"].is_alive()
                # A worker can exit after sending a phase update or its final result.
                if dead and not state.get("pipe_closed") and conn.poll():
                    continue
                if dead or now - state["since"] > limit:
                    retire_worker(conn)
                    if state["case_id"] is None:
                        reason = (
                            f"exit={state['process'].exitcode}" if dead else "startup timed out"
                        )
                        retry_start(state["cpu"], reason)
                        continue
                    if (phase == "method" or (top_k and phase == "comparison")) and state[
                        "process"
                    ].exitcode == -signal.SIGALRM:
                        dead = False
                    if top_k:
                        attempt = state["attempt"]
                        status = "crash" if dead else "timeout"
                        if phase == "comparison":
                            attempt.decisions.append({"decision": "inconclusive", "status": status})
                        else:
                            attempt.status = status
                            attempt.error = f"Worker {status} in {phase}"
                            attempt.interrupted_phase = phase
                            if phase == "method":
                                attempt.method_ms = min(timeout, now - state["since"]) * 1000
                                if not dead:
                                    attempt.method_ms = timeout * 1000
                        advance(attempt)
                        to_launch.append(state["cpu"])
                        continue
                    record = state["record"]
                    if record is None:
                        record = {
                            "status": "crash" if dead else "timeout",
                            "decision": None,
                            "method_ms": timeout * 1000 if phase == "method" and not dead else None,
                        }
                    else:
                        record["decision"] = "inconclusive"
                    record.update(
                        error=f"Worker {'exited' if dead else 'timed out'} in {phase}",
                        interrupted_phase=phase,
                    )
                    save(state["case_id"], record)
                    to_launch.append(state["cpu"])
            if now - last_report > 30:
                print(f"{method}: {completed} new attempts, {now - started:.0f}s", flush=True)
                last_report = now
        if awaiting_score or next_case() is not None:
            raise RuntimeError("All worker slots unavailable with cases still pending")
    finally:
        for conn in list(active):
            retire_worker(conn)
        results.commit()
        results.close()
        scratch.cleanup()
    print(
        f"{method}: completed {completed} new attempts in {time.monotonic() - started:.1f}s",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--method", choices=DATASET_METHOD_IDS, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument(
        "--comparison-timeout",
        type=float,
        help="Graph comparison wall time in seconds (default: source limit; may shorten a pinned limit)",
    )
    parser.add_argument(
        "--top-k",
        type=int,
        metavar="K",
        help="Score up to K ordered candidates per case (" + ", ".join(RANKED_METHOD_IDS) + ")",
    )
    args = parser.parse_args()
    run(
        args.cases,
        args.out,
        args.method,
        args.workers,
        args.timeout,
        args.comparison_timeout,
        top_k=args.top_k,
    )


if __name__ == "__main__":
    main()
