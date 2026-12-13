"""Aggregate every conformer with equal weight per parent molecule."""

from __future__ import annotations

import argparse
import json
import sqlite3
import zlib
from collections import Counter
from pathlib import Path

from benchmarks.dataset_xyz_benchmark.prepare import file_hash


def ranked_summary(db, top_k, eligible):
    import numpy as np

    cutoffs = sorted({k for k in (1, 3, 5, 10, top_k) if k <= top_k})
    hits = dict.fromkeys(cutoffs, 0)
    timings = []
    runs = Counter()
    for ms, status, first_hit, count in db.execute("""
        SELECT r.method_ms,r.status,r.first_hit,r.candidate_count FROM results r JOIN inputs.cases c ON c.id=r.case_id
        WHERE c.reference_status='valid'
    """):
        if ms is not None:
            timings.append(ms)
        if first_hit is not None:
            for k in cutoffs:
                hits[k] += int(first_hit <= k)
        if status == "ok":
            status = "complete"
        elif status == "timeout" and ms is not None:
            status = "partial_timeout" if count else "timeout_without_candidate"
        runs[status] += 1
    return {
        "top_k": {
            str(k): {"matches": n, "rate": n / eligible if eligible else None}
            for k, n in hits.items()
        },
        "generation_counts": dict(runs),
        "timed_calls": len(timings),
        "p50_ms": float(np.percentile(timings, 50)) if timings else None,
        "p95_ms": float(np.percentile(timings, 95)) if timings else None,
    }


def graph_delivery(db):
    """Measure delivery across all inputs, including those without a reference."""
    import numpy as np

    total = attempted = returned = 0
    times = []
    for status, case_id, ms, decision, blob in db.execute("""
        SELECT c.reference_status, r.case_id, r.method_ms, r.decision, r.detail
        FROM inputs.cases c LEFT JOIN results r ON r.case_id=c.id
        WHERE c.reference_status IN ('valid','unresolved') AND c.multiplicity IS NOT NULL
    """):
        total += 1
        if case_id is None:
            continue
        attempted += 1
        record = json.loads(zlib.decompress(blob))
        if status != "valid" and (decision is not None or record.get("rank_decisions")):
            raise ValueError(f"Unexpected decision without a reference for case {case_id}")
        returned += bool(record.get("graph_returned") or record.get("candidate_count"))
        if ms is not None:
            times.append(ms)
    return {
        "inputs": total,
        "attempted": attempted,
        "returned": returned,
        "coverage": returned / total if total else None,
        "timed": len(times),
        "p50_ms": float(np.percentile(times, 50)) if times else None,
        "p95_ms": float(np.percentile(times, 95)) if times else None,
    }


def summarize(cases, results, *, allow_partial=False):
    provenance_path = results.with_name(results.stem + "-provenance.json")
    if not provenance_path.exists():
        raise ValueError("Result provenance is missing")
    provenance = json.loads(provenance_path.read_text())
    if provenance["case_store_sha256"] != file_hash(cases):
        raise ValueError("Results belong to a different case store")
    with sqlite3.connect(f"{results.resolve().as_uri()}?mode=ro", uri=True) as db:
        db.execute("ATTACH DATABASE ? AS inputs", (f"{cases.resolve().as_uri()}?mode=ro",))
        source = json.loads(
            db.execute("SELECT value FROM inputs.metadata WHERE key='provenance'").fetchone()[0]
        )
        if not source["complete"]:
            raise ValueError("Case store preparation is incomplete")
        delivery = graph_delivery(db) if source.get("measure_unresolved") else None
        measured = delivery is None or delivery["attempted"] == delivery["inputs"]
        if not measured and not allow_partial:
            raise ValueError("Incomplete run over inputs without a scoring reference")
        eligible, attempted, matched = db.execute("""
            SELECT count(*), count(r.case_id), coalesce(sum(r.decision='equivalent'),0)
            FROM inputs.cases c LEFT JOIN results r ON c.id=r.case_id
            WHERE c.reference_status='valid'
        """).fetchone()
        if attempted != eligible and not allow_partial:
            raise ValueError(
                f"Incomplete run: {attempted}/{eligible} eligible conformers attempted"
            )
        groups = db.execute("""
            SELECT c.molecule, count(*), count(r.case_id), coalesce(sum(r.decision='equivalent'),0),
                   coalesce(sum(r.decision='not_equivalent'),0), coalesce(sum(r.decision='inconclusive'),0)
            FROM inputs.cases c LEFT JOIN results r ON c.id=r.case_id
            WHERE c.reference_status='valid' GROUP BY c.molecule
        """).fetchall()
        macro = (
            sum(matches / total for _, total, _, matches, _, _ in groups) / len(groups)
            if groups
            else None
        )
        timeout_counts = {}
        if "timeout_seconds" in provenance:
            phases = Counter({"input": 0, "method": 0})
            for (detail,) in db.execute("""
                SELECT r.detail FROM results r JOIN inputs.cases c ON c.id=r.case_id
                WHERE c.reference_status='valid' AND r.status='timeout'
            """):
                record = json.loads(zlib.decompress(detail))
                phases[record.get("interrupted_phase") or "unspecified"] += 1
            timeout_counts = {"timeout_counts_by_phase": dict(phases)}
        return {
            **timeout_counts,
            **({"graph_delivery": delivery} if delivery is not None else {}),
            **(ranked_summary(db, provenance["top_k"], eligible) if "top_k" in provenance else {}),
            "schema": 2,
            "provenance": provenance,
            "dataset": source["dataset"],
            "pilot": source.get("pilot", False),
            "complete": attempted == eligible and measured,
            "source_molecules": source["molecules"],
            "source_conformers": source["cases"],
            "reference_statuses": source["reference_statuses"],
            "eligible_molecules": len(groups),
            "eligible_conformers": eligible,
            "attempted_eligible_conformers": attempted,
            "matched_conformers": matched,
            "molecule_macro_match_rate": macro,
            "all_eligible_conformers_match_molecule_rate": sum(
                matches == total for _, total, _, matches, _, _ in groups
            )
            / len(groups)
            if groups
            else None,
            "conformer_micro_match_rate": matched / eligible if eligible else None,
            "decision_counts": dict(
                db.execute(
                    "SELECT coalesce(r.decision,'unassessed'),count(*) FROM inputs.cases c LEFT JOIN results r ON c.id=r.case_id WHERE c.reference_status='valid' GROUP BY r.decision"
                )
            ),
            "aggregation": "mean over parents of matched/eligible conformers; every released conformer is imported; no energy, degeneracy or Boltzmann weighting; failures count as unmatched; unresolved/excluded source references reported separately",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--allow-partial", action="store_true")
    args = parser.parse_args()
    result = summarize(args.cases, args.results, allow_partial=args.allow_partial)
    text = json.dumps(result, indent=2) + "\n"
    if args.out:
        args.out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
