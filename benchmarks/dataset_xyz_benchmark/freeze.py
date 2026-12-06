"""Freeze the five-dataset, seven-method release benchmark outside the source tree."""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sqlite3
import tempfile
import zipfile
import zlib
from contextlib import closing
from pathlib import Path

from benchmarks.dataset_xyz_benchmark.prepare import file_hash


DATASETS = ("geom-qm9", "geom-drugs", "borylxat", "tmqmg-corrected", "bde")


# This exporter reproduces the historical seven-method single-graph release.
RELEASE_METHOD_IDS = (
    "rdkit_determine_bonds",
    "openbabel_read_xyz",
    "cell2mol_v2",
    "molgr_fallback",
    "molgr_cpp",
    "xyzgraph_cheminf_full",
    "xyz2mol_tm",
)


def read_db(path):
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True))


def csv_member(archive, name):
    return io.TextIOWrapper(archive.open(name, "w"), encoding="utf-8", newline="")


def export_method(archive, dataset, method, results, ids, source_hash, commit):
    provenance = (results / f"{method}-provenance.json").read_text()
    meta = json.loads(provenance)
    if (
        meta["method"] != method
        or meta["source"]["dataset"] != dataset
        or meta["case_store_sha256"] != source_hash
        or meta["environment"]["source_commit"] != commit
    ):
        raise ValueError(f"Inconsistent provenance for {dataset}/{method}")
    archive.writestr(f"{dataset}/{method}-provenance.json", provenance)
    timings = []
    seen = set()
    counts = {"match": 0, "mismatch": 0, "inconclusive": 0, "failed": 0}
    counts.update(
        api_ok=0,
        api_error=0,
        input_timeout=0,
        reconstruction_timeout=0,
        crash=0,
        matches_with_api_error=0,
    )
    decisions = {
        "equivalent": "match",
        "not_equivalent": "mismatch",
        "inconclusive": "inconclusive",
        None: "failed",
    }
    with read_db(results / f"{method}.sqlite") as db, csv_member(
        archive, f"{dataset}/{method}.csv"
    ) as f:
        writer = csv.writer(f)
        writer.writerow(
            (
                "case_id",
                "method_ms",
                "status",
                "decision",
                "comparison_reason",
                "error",
                "upstream_entry",
                "interrupted_phase",
            )
        )
        for case, ms, status, decision, detail in db.execute(
            "SELECT case_id,method_ms,status,decision,detail FROM results ORDER BY case_id"
        ):
            if status == "skipped":
                raise ValueError(f"{dataset}/{method}/{case} skipped by adapter")
            seen.add(case)
            counts[decisions[decision]] += 1
            record = json.loads(zlib.decompress(detail))
            phase = record.get("interrupted_phase")
            if status == "timeout":
                if phase == "input":
                    status_column = "input_timeout"
                    ms = None
                elif phase == "method":
                    status_column = "reconstruction_timeout"
                    ms = meta["timeout_seconds"] * 1000
                else:
                    raise ValueError(
                        f"Unknown timeout phase for {dataset}/{method}/{case}: {phase}"
                    )
            else:
                status_column = {"ok": "api_ok", "error": "api_error", "crash": "crash"}[status]
            counts[status_column] += 1
            if status == "error" and decision == "equivalent":
                counts["matches_with_api_error"] += 1
            if ms is not None:
                timings.append(ms)
            writer.writerow(
                (
                    case,
                    ms,
                    status,
                    decision,
                    record.get("comparison_reason"),
                    record.get("error"),
                    record.get("upstream_entry"),
                    phase,
                )
            )
    if seen != ids:
        raise ValueError(f"Incomplete case coverage for {dataset}/{method}")
    timings.sort()
    row = dict(
        dataset=dataset, method=method, eligible=len(ids), **counts, timed_attempts=len(timings)
    )
    for percentile in (5, 25, 50, 75, 95, 99):
        pos = (len(timings) - 1) * percentile / 100
        if timings:
            lo = int(pos)
            value = timings[lo] + (pos - lo) * (
                timings[min(lo + 1, len(timings) - 1)] - timings[lo]
            )
        else:
            value = None
        row[f"all_p{percentile:02}_ms"] = value
    return row


def freeze(datasets, commit, output):
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("Supply the full measured Git commit")
    if set(datasets) != set(DATASETS):
        raise ValueError(f"Expected exactly these datasets: {DATASETS}")
    output.mkdir(parents=True, exist_ok=True)
    filename = f"molgr-benchmark-{commit}.zip"
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        archive_path = Path(tmp) / filename
        rows = []
        with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for dataset in DATASETS:
                cases, results = datasets[dataset]
                with read_db(cases) as db, csv_member(archive, f"{dataset}/cases.csv") as f:
                    source = json.loads(
                        db.execute("SELECT value FROM metadata WHERE key='provenance'").fetchone()[
                            0
                        ]
                    )
                    if (
                        source["dataset"] != dataset
                        or not source["complete"]
                        or source.get("pilot")
                    ):
                        raise ValueError(f"Expected full {dataset} input")
                    ids = set()
                    writer = csv.writer(f)
                    writer.writerow(("case_id", "molecule", "conformer"))
                    for row in db.execute(
                        "SELECT id,molecule,conformer FROM cases WHERE reference_status='valid' AND multiplicity IS NOT NULL ORDER BY id"
                    ):
                        ids.add(row[0])
                        writer.writerow(row)
                if not ids or len(ids) != source["reference_statuses"]["valid"]:
                    raise ValueError(f"Unexpected eligible count for {dataset}")
                source_hash = file_hash(cases)
                for method in RELEASE_METHOD_IDS:
                    rows.append(
                        export_method(archive, dataset, method, results, ids, source_hash, commit)
                    )
            with csv_member(archive, "summary.csv") as f:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        checksum = filename + ".sha256"
        (Path(tmp) / checksum).write_text(f"{file_hash(archive_path)}  {filename}\n")
        archive_path.replace(output / filename)
        (Path(tmp) / checksum).replace(output / checksum)
    return output / filename


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset", nargs=3, action="append", required=True, metavar=("NAME", "CASES", "RESULTS")
    )
    parser.add_argument("--commit", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if len(args.dataset) != len(DATASETS):
        parser.error("Specify each of the five datasets once")
    print(
        freeze(
            {name: (Path(cases), Path(results)) for name, cases, results in args.dataset},
            args.commit,
            args.out,
        )
    )


if __name__ == "__main__":
    main()
