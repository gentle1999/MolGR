"""Exercise the latency supervisor with synthetic workers and a temporary case store."""

import csv
import io
import json
import os
import signal
import sqlite3
import time
import zipfile
from multiprocessing.connection import Connection
from multiprocessing.process import BaseProcess
from pathlib import Path

import pytest


pytestmark = pytest.mark.skipif(not hasattr(os, "sched_setaffinity"), reason="Linux latency runner")


def synthetic_worker(conn, cpu, source, method, log, policy, timeout, scratch):
    # Simulate an interpreter dying before its first ready message.
    try:
        Path(source).with_suffix(".started").touch(exist_ok=False)
    except FileExistsError:
        pass
    else:
        return
    conn.send(("ready", None))
    while True:
        case = conn.recv()
        if case is None:
            return
        if case == 1:
            time.sleep(60)  # The input watchdog kills this worker.
        conn.send(("method", None))
        if case == 2:
            signal.signal(signal.SIGALRM, signal.SIG_DFL)
            os.kill(os.getpid(), signal.SIGALRM)
        record = {"status": "ok", "decision": None, "method_ms": 80 if case == 3 else 20}
        conn.send(("comparison", record))
        if case == 3:
            time.sleep(60)  # The comparison watchdog preserves the 80 ms measurement.
        record["decision"] = "equivalent"
        conn.send(("result", record))


@pytest.fixture
def store(tmp_path):
    from benchmarks.dataset_xyz_benchmark.comparison import DEFAULT_POLICY
    from benchmarks.dataset_xyz_benchmark.prepare import SCHEMA_VERSION

    path = tmp_path / "input.sqlite"
    meta = {
        "schema": SCHEMA_VERSION,
        "dataset": "test",
        "comparison_policy": DEFAULT_POLICY,
        "complete": True,
        "cases": 4,
        "molecules": 4,
        "reference_statuses": {"valid": 4},
    }
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE metadata(key, value)")
        db.execute("INSERT INTO metadata VALUES ('provenance', ?)", (json.dumps(meta),))
        db.execute(
            "CREATE TABLE cases(id INTEGER PRIMARY KEY, molecule, multiplicity, reference_status)"
        )
        db.executemany(
            "INSERT INTO cases VALUES (?, ?, 1, 'valid')", [(i, str(i)) for i in range(1, 5)]
        )
    return path


def test_undelivered_case_and_failed_start_recover_with_separate_timeouts(
    store, tmp_path, monkeypatch
):
    from benchmarks.dataset_xyz_benchmark import run as runner
    from benchmarks.dataset_xyz_benchmark.freeze import export_method
    from benchmarks.dataset_xyz_benchmark.prepare import file_hash
    from benchmarks.dataset_xyz_benchmark.report import summarize

    deliveries = []
    send = Connection.send

    def fail_first_delivery(conn, message):
        if isinstance(message, int):
            deliveries.append(message)
            if len(deliveries) == 1:
                raise BrokenPipeError("injected delivery failure")
        send(conn, message)

    monkeypatch.setattr(Connection, "send", fail_first_delivery)
    monkeypatch.setattr(runner, "worker", synthetic_worker)
    monkeypatch.setattr(runner, "INPUT_TIMEOUT_SECONDS", 0.3)
    monkeypatch.setattr(runner, "runtime_environment", lambda: {"source_commit": "test"})
    method = "molgr_cpp"
    out = tmp_path / "result"
    runner.run(store, out, method, 1, timeout=10, comparison_timeout=0.3)
    assert deliveries == [1, 1, 2, 3, 4]
    db_path = out / (method + ".sqlite")
    with sqlite3.connect(db_path) as db:
        assert db.execute(
            "SELECT case_id,status,method_ms,decision FROM results ORDER BY case_id"
        ).fetchall() == [
            (1, "timeout", None, None),
            (2, "timeout", 10000, None),
            (3, "ok", 80, "inconclusive"),
            (4, "ok", 20, "equivalent"),
        ]
    assert summarize(store, db_path)["timeout_counts_by_phase"] == {"input": 1, "method": 1}
    with zipfile.ZipFile(io.BytesIO(), "w") as archive:
        row = export_method(
            archive, "test", method, out, set(range(1, 5)), file_hash(store), "test"
        )
        per_case = list(csv.DictReader(archive.read(f"test/{method}.csv").decode().splitlines()))
    assert [
        row[k] for k in ("input_timeout", "reconstruction_timeout", "timed_attempts", "all_p50_ms")
    ] == [1, 1, 3, 80]
    assert [r["interrupted_phase"] for r in per_case] == ["input", "method", "comparison", ""]
    assert [r["method_ms"] for r in per_case][:2] == ["", "10000"]
    runner.run(store, out, method, 1, timeout=10, comparison_timeout=0.3)
    assert deliveries == [1, 1, 2, 3, 4]


def test_unavailable_slots_retry_five_times_without_recording_cases(store, tmp_path, monkeypatch):
    from benchmarks.dataset_xyz_benchmark import run as runner

    attempts = []

    def unavailable(process):
        attempts.append(process)
        raise OSError("injected spawn failure")

    monkeypatch.setattr(BaseProcess, "start", unavailable)
    out = tmp_path / "result"
    with pytest.raises(RuntimeError, match="cases still pending"):
        runner.run(store, out, "molgr_cpp", 1)
    assert len(attempts) == 5
    with sqlite3.connect(out / "molgr_cpp.sqlite") as db:
        assert db.execute("SELECT count(*) FROM results").fetchone() == (0,)


def worker_with_unavailable_slot(conn, cpu, source, method, log, policy, timeout, scratch):
    if cpu == 0:
        return
    conn.send(("ready", None))
    while conn.recv() is not None:
        conn.send(("result", {"method_ms": 20, "status": "ok", "decision": "equivalent"}))


def test_other_slot_finishes_cases_after_startup_failures(store, tmp_path, monkeypatch, capsys):
    from benchmarks.dataset_xyz_benchmark import run as runner

    monkeypatch.setattr(runner, "worker", worker_with_unavailable_slot)
    monkeypatch.setattr(runner, "worker_cpus", lambda workers: [0, 1])
    out = tmp_path / "result"
    runner.run(store, out, "molgr_cpp", 2)
    assert "CPU 0: disabling worker slot" in capsys.readouterr().out
    with sqlite3.connect(out / "molgr_cpp.sqlite") as db:
        assert db.execute("SELECT count(*) FROM results WHERE status='ok'").fetchone() == (4,)


def ranked_worker(conn, cpu, source, method, log, policy, timeout, scratch, top_k):
    from rdkit import Chem

    from benchmarks.dataset_xyz_benchmark.ranked import generate

    class PrefixMethod:
        method_id = "arc_perceive"

        def iter_candidates(self, case, *, top_k):
            if case == 4:
                time.sleep(20)
            yield Chem.MolFromSmiles("C")
            if case == 1:
                time.sleep(20)
            yield Chem.MolFromSmiles("N")
            yield Chem.MolFromSmiles("O")

    signal.signal(signal.SIGALRM, signal.SIG_DFL)
    conn.send(("ready", None))
    while True:
        request = conn.recv()
        if request is None:
            return
        if isinstance(request, int):
            generate(conn, PrefixMethod(), request, top_k, timeout)
        else:
            case_id, graph = request
            atom = Chem.Mol(graph).GetAtomWithIdx(0).GetSymbol()
            if case_id == 2 and atom == "C":
                time.sleep(20)
            hit = (case_id == 1 and atom == "C") or (case_id == 2 and atom == "O")
            conn.send(("scored", {"decision": "equivalent" if hit else "not_equivalent"}))


def test_ranked_prefix_and_later_hits_survive_separate_watchdogs(store, tmp_path, monkeypatch):
    import zlib

    from benchmarks.dataset_xyz_benchmark import run as runner
    from benchmarks.dataset_xyz_benchmark.report import summarize

    monkeypatch.setattr(runner, "worker", ranked_worker)
    monkeypatch.setattr(runner, "runtime_environment", lambda: {"source_commit": "test"})
    out = tmp_path / "ranked"
    options = {"timeout": 0.3, "comparison_timeout": 0.3, "top_k": 10}
    runner.run(store, out, "molgr_cpp", 1, **options)
    result = out / "molgr_cpp.sqlite"
    with sqlite3.connect(result) as db:
        records = [
            json.loads(zlib.decompress(blob))
            for (blob,) in db.execute("SELECT detail FROM results ORDER BY case_id")
        ]
    assert [r["first_hit"] for r in records] == [1, 3, None, None]
    assert [r["candidate_count"] for r in records] == [1, 3, 3, 0]
    assert records[0]["method_ms"] == records[3]["method_ms"] == 300
    assert records[1]["rank_decisions"][0] == {"decision": "inconclusive", "status": "timeout"}
    report = summarize(store, result)
    assert report["top_k"] == {
        str(k): {"matches": n, "rate": n / 4} for k, n in [(1, 1), (3, 2), (5, 2), (10, 2)]
    }
    assert report["generation_counts"] == {
        "partial_timeout": 1,
        "complete": 2,
        "timeout_without_candidate": 1,
    }
    assert report["timed_calls"] == 4
    assert report["p95_ms"] == 300
    runner.run(store, out, "molgr_cpp", 1, **options)
    assert summarize(store, result) == report
    with pytest.raises(ValueError, match="provenance differs"):
        runner.run(store, out, "molgr_cpp", 1, **{**options, "top_k": 1})
    with pytest.raises(ValueError, match="single-graph"):
        runner.run(store, out, "rdkit_determine_bonds", 1, top_k=10)
    with pytest.raises(ValueError, match="positive integer"):
        runner.run(store, out, "molgr_cpp", 1, top_k=0)
