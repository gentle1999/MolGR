"""Package the audited seven-dataset run or verify an extracted release offline."""

import argparse
import csv
import hashlib
import importlib.util
import json
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import zipfile
from collections import Counter
from contextlib import closing
from pathlib import Path


HERE = Path(__file__).resolve().parent
# Pin the standard-library checker that actually ran in the benchmark container.
CHECKER_SHA256 = "6a2e20228761f5b6a7b3595629d314d28900a8afa50fb7b431261db3611ff5ad"
README = """# MolGR seven-dataset benchmark

MolGR v0.1.12 (official wheel). Both backends and the shared evaluator used
the same release. See versions.csv for the ten implementations and their sources.

After checking the ZIP against its .sha256 sidecar, extract it and run
`python3 verify.py` with Python 3.10 or later. This needs only the standard
library. It verifies the file hashes, case IDs, per-rank decisions, first hits,
outcomes and pooled timing percentiles. It replays the saved decisions without
running reconstruction or comparing molecular graphs again.

- tables/summary.csv has 90 rows for seven datasets and two whole-dataset groups.
  tables/pooled.csv gives the ten overall results. tables/diagnostics.csv
  separates failures, timeouts and inconclusive decisions.
- cases/*.csv indexes 566,800 inputs. Octa-MK and Duan share spin.csv.
  Only the 566,540 valid references enter match rates. The other 260 inputs
  contribute to timing and graph delivery. Join on (store, case_id).
- results/<store>/<runner>/<runner>.sqlite contains the original results table.
  Read status, decision and method_ms directly. Ranked runs also store first_hit
  and candidate_count. Decode detail with json.loads(zlib.decompress(blob)).
  rank_decisions ends at the first hit. Generation has a 10 s deadline and
  each candidate comparison has a separate 5 s deadline.
- tables/tasks.csv records the hashes of the 60 original result databases,
  their task summaries and the source databases. The six source databases,
  external runtimes and container image are separate from this archive.
- deployment/ preserves the measured adapters, dependency lock, launch scripts
  and checker. The server paths in these records describe the original run.
  See benchmarks/dataset_xyz_benchmark in the MolGR repository for fresh runs.
  The reference sources include tmQMg-Corrected and TMC-SpinPairs (both
  v2026-12-12). See their sources/DATA-LICENSE.md files for attributions.
  https://github.com/gentle1999/tmQMg-Corrected
  https://github.com/gentle1999/TMC-SpinPairs
- figures/ contains the two SVG and PDF figures. Run `python3 render_benchmark.py`
  with Matplotlib 3.10.9 and Arial to redraw the SVGs. --pdf adds PDFs.

The ZIP filename identifies the measured MolGR release commit. The benchmark
harness is recorded separately in deployment/project. The release code is
covered by LICENSE. Upstream datasets retain their own terms.
"""


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_hashes(path, base):
    for line in path.read_text().splitlines():
        digest, name = line.split("  ", 1)
        file = base / name
        if base.resolve() not in file.resolve().parents or sha(file) != digest:
            raise ValueError(f"Checksum mismatch: {name}")


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def case_index(source, target, store):
    spin = store == "spin"
    query = "SELECT id,molecule,conformer,charge,multiplicity,reference_status,"
    query += "evidence" if spin else "NULL"
    query += " FROM cases WHERE reference_status='valid'"
    if spin:
        query += " OR reference_status='unresolved'"
    db_uri = source.resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(db_uri, uri=True)) as db, target.open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            (
                "case_id",
                "dataset",
                "molecule",
                "conformer",
                "charge",
                "multiplicity",
                "reference_status",
            )
        )
        for i, molecule, conf, charge, mult, status, evidence in db.execute(query + " ORDER BY id"):
            dataset = json.loads(evidence)["source"] if spin else store
            writer.writerow((i, dataset, molecule, conf, charge, mult, status))


def read_index(root, store, audit):
    digest = hashlib.sha256()
    cases = {}
    with (root / "cases" / f"{store}.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            i = int(row["case_id"])
            status = row["reference_status"]
            dataset = row["dataset"]
            if dataset not in (("Octa-MK", "Duan") if store == "spin" else (store,)):
                raise ValueError(f"Unexpected dataset at {store}/{i}")
            audit.line_hash(digest, (i, row["molecule"], row["conformer"], status))
            cases[i] = dataset, status == "valid"
    if digest.hexdigest() != audit.ID_HASHES[store]:
        raise ValueError(f"Case index mismatch: {store}")
    return cases


def check_table(root, filename, rows):
    saved = read_csv(root / "tables" / filename)
    expected = [{k: str(v) for k, v in r.items()} for r in rows]
    if saved != expected:
        raise ValueError(f"Recomputed results differ from {filename}")


def verify(root):
    check_hashes(root / "SHA256SUMS", root)
    check_hashes(root / "results/deployment.sha256", root / "deployment")
    checker = root / "deployment/verify_results.py"
    if sha(checker) != CHECKER_SHA256:
        raise ValueError("Unexpected server verifier")
    spec = importlib.util.spec_from_file_location("verify_results", checker)
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    versions = read_csv(root / "versions.csv")
    if {r["runner_id"]: r["name"] for r in versions} != audit.METHODS:
        raise ValueError("Method manifest mismatch")
    code = sorted((root / "deployment/project/benchmarks").rglob("*.py"))
    fingerprint = hashlib.sha256("".join(sha(p) for p in code).encode()).hexdigest()
    tasks, data = [], {}
    for store in audit.INPUTS:
        digest = audit.STORE_HASHES[store]
        cases = read_index(root, store, audit)
        folder = root / "results" / store
        source = json.loads((folder / "molgr_cpp/summary.json").read_text())["provenance"]["source"]
        for runner in audit.METHODS:
            counts, times, task = audit.read_task(
                folder / runner, store, runner, (source, digest, cases)
            )
            audit.check_runtime(task)
            if task["code_sha256"] != fingerprint:
                raise ValueError(f"Measured benchmark source differs for {store}/{runner}")
            tasks.append(task)
            for dataset in counts:
                data[dataset, runner] = counts[dataset], times[dataset]
    check_table(root, "tasks.csv", tasks)
    summary, diagnostics = audit.build_tables(data)
    check_table(root, "summary.csv", summary)
    check_table(root, "diagnostics.csv", diagnostics)
    pooled = []
    for runner in audit.METHODS:
        parts = [data[name, runner] for name in audit.EXPECTED]
        totals = sum((part[0] for part in parts), Counter())
        row = audit.report_row("", "", runner, totals, [v for _, times in parts for v in times])
        del row["group"], row["dataset"]
        pooled.append(row)
    check_table(root, "pooled.csv", sorted(pooled, key=lambda row: -row["hits_at_1"]))
    print("Verified 5,668,000 calls, 5,665,400 scored, 90 dataset/group rows and 10 pooled rows.")


def stage(run, cases, target):
    project = HERE.parent
    check_hashes(run / "results/deployment.sha256", run / "deployment")
    check_hashes(run / "tables/SHA256SUMS", run / "tables")
    if sha(run / "deployment/verify_results.py") != CHECKER_SHA256:
        raise ValueError("Unexpected server verifier")
    for filename in ("summary.csv", "pooled.csv"):
        if sha(run / "tables" / filename) != sha(project / "docs/benchmarks" / filename):
            raise ValueError(f"Published {filename} differs from this run")
    versions = run / "versions.csv"
    if sha(versions) != sha(project / "benchmarks/versions.csv"):
        raise ValueError("Software manifest differs from this run")
    manifest = read_csv(versions)
    commit = next(row["commit"] for row in manifest if row["runner_id"] == "molgr_cpp")
    inputs = json.loads((run / "results/inputs.json").read_text())
    tasks = read_csv(run / "tables/tasks.csv")
    expected = {(store, row["runner_id"]) for store in inputs for row in manifest}
    if len(tasks) != 60 or {(t["task"], t["runner_id"]) for t in tasks} != expected:
        raise ValueError("Expected six stores and ten methods")
    (target / "cases").mkdir()
    for store, info in inputs.items():
        source = cases / ("spin-wbo.sqlite" if store == "spin" else f"{store}.sqlite")
        if sha(source) != info["sha256"]:
            raise ValueError(f"Unexpected input database for {store}")
        case_index(source, target / "cases" / f"{store}.csv", store)
    files = ["versions.csv", "backend-comparison.csv"]
    files += [f"tables/{name}.csv" for name in ("summary", "pooled", "tasks", "diagnostics")]
    files += [
        f"results/{name}"
        for name in ("environment.json", "inputs.json", "started", "verified", "deployment.sha256")
    ]
    files += [
        f"deployment/{name}"
        for name in ("verify_results.py", "preflight.py", "matrix.sh", "launch.sh")
    ]
    for task in tasks:
        runner = task["runner_id"]
        folder = f"results/{task['task']}/{runner}"
        summary = run / folder / "summary.json"
        record = json.loads(summary.read_text())["provenance"]
        if (
            sha(summary) != task["summary_sha256"]
            or sha(run / folder / f"{runner}.sqlite") != task["sqlite_sha256"]
            or record["environment"]["source_commit"] != commit
        ):
            raise ValueError(f"Unexpected task records for {folder}")
        files += [
            f"{folder}/{name}"
            for name in ("summary.json", f"{runner}.sqlite", f"{runner}-provenance.json")
        ]
    for name in files:
        (target / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(run / name, target / name)
    src = run / "deployment/project"
    shutil.copytree(
        src, target / "deployment/project", ignore=shutil.ignore_patterns("__pycache__")
    )
    for figure in ("benchmark-singlets.svg", "benchmark-nonsinglets.svg"):
        if sha(run / "figures" / figure) != sha(project / "docs/assets" / figure):
            raise ValueError(f"Published {figure} differs from this run")
    shutil.copytree(run / "figures", target / "figures")
    for ext in ("xlsx", "pdf"):
        shutil.copyfile(run / f"MolGR-v0.1.12-benchmark-3plus4.{ext}", target / f"benchmark.{ext}")
    shutil.copyfile(project / "LICENSE", target / "LICENSE")
    shutil.copyfile(HERE / "render_benchmark.py", target / "render_benchmark.py")
    shutil.copyfile(__file__, target / "verify.py")
    (target / "README.md").write_text(README, encoding="utf-8")
    (target / "SHA256SUMS").write_text(
        "".join(
            f"{sha(p)}  {p.relative_to(target).as_posix()}\n"
            for p in sorted(target.rglob("*"))
            if p.is_file()
        )
    )
    return commit


def freeze(run, cases, out):
    out.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        root = Path(tmp) / "bundle"
        root.mkdir()
        commit = stage(run, cases, root)
        archive = Path(tmp) / f"molgr-benchmark-{commit}.zip"
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as z:
            for file in sorted(root.rglob("*")):
                if file.is_file():
                    info = zipfile.ZipInfo(file.relative_to(root).as_posix())
                    info.compress_type = zipfile.ZIP_DEFLATED
                    with file.open("rb") as source, z.open(info, "w") as dest:
                        shutil.copyfileobj(source, dest, 1024 * 1024)
        print("Checking the extracted ZIP...", flush=True)
        extracted = Path(tmp) / "extracted"
        with zipfile.ZipFile(archive) as z:
            z.extractall(extracted)
        subprocess.run([sys.executable, "-I", "-S", "verify.py"], cwd=extracted, check=True)
        dest = out / archive.name
        digest = sha(archive)
        if dest.exists() and sha(dest) != digest:
            raise FileExistsError(f"Refusing to replace a different archive at {dest}")
        checksum = archive.with_suffix(".zip.sha256")
        checksum.write_text(f"{digest}  {dest.name}\n")
        archive.replace(dest)
        checksum.replace(out / checksum.name)
        print(digest, dest)


if __name__ == "__main__":
    if sys.version_info < (3, 10):
        raise SystemExit("The archived server checker requires Python 3.10 or later.")
    if Path(__file__).name == "verify.py":
        verify(HERE)
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument(
            "--run", type=Path, required=True, help="Original audited run directory"
        )
        parser.add_argument(
            "--cases", type=Path, required=True, help="Six original SQLite input stores"
        )
        parser.add_argument("--out", type=Path, default=Path(".local/exports"))
        args = parser.parse_args()
        freeze(args.run, args.cases, args.out)
