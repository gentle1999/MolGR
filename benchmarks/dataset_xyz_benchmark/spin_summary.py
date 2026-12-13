"""Export Octa-MK and Duan results with Python 3.10+ or independently verify an extracted copy.

python3 spin_summary.py cases.sqlite raw output
python3 output/verify.py
"""

import argparse
import csv
import hashlib
import json
import math
import shutil
import sqlite3
import sys
import zlib
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory


SOURCE_SIZES = {"Octa-MK": 3612, "Duan": 2940}
COUNT = sum(SOURCE_SIZES.values())
RANKED = ("molgr_cpp", "molgr_fallback", "yarp", "arc_perceive")
METHODS = RANKED + (
    "rdkit_determine_bonds",
    "openbabel_read_xyz",
    "xyz2mol_tm",
    "xyzgraph_cheminf_full",
    "cell2mol_v2",
    "tmc_lewisgen",
)
GROUPS = ("all", *SOURCE_SIZES)
DECISIONS = ("equivalent", "not_equivalent", "inconclusive")
KEYS = (
    "case_id",
    "source_index",
    "charge",
    "multiplicity",
    "source",
    "refcode",
    "pair_id",
    "molecule",
    "spin_label",
    "metal",
    "metal_ox",
    "reference_status",
)
csv.field_size_limit(64 * 1024 * 1024)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


@contextmanager
def dbread(path):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        check(db.execute("pragma quick_check").fetchone()[0] == "ok", f"SQLite integrity: {path}")
        yield db


def dump(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def state_hash(inputs):
    return hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()


def as_json(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def export_cases(path, out):
    cases = {}
    with dbread(path) as db:
        meta = json.loads(
            db.execute("select value from metadata where key='provenance'").fetchone()[0]
        )
        for r in db.execute("select * from cases order by id"):
            ev = json.loads(r["evidence"])
            cid = r["id"]
            check(ev["source_index"] == cid - 1, f"Invalid source index {cid}")
            check(
                isinstance(ev["issues"], list) and all(isinstance(s, str) for s in ev["issues"]),
                f"Issues {cid}",
            )
            check(
                r["dataset"] == "spin-wbo" and r["conformer"] == ev["spin_label"], f"Source {cid}"
            )
            if r["reference_status"] == "valid":
                check(
                    r["reference_native"]
                    and hashlib.sha256(r["reference_native"]).hexdigest() == r["reference_sha256"],
                    f"Invalid reference digest {cid}",
                )
            else:
                check(
                    r["reference_native"] is None and not r["reference_sha256"],
                    f"Unexpected reference {cid}",
                )
            xyz = zlib.decompress(r["xyz"])
            # Preserve the archived state digest. Keep this verifier
            # usable outside a MolGR installation with just the standard library.
            inputs = {
                "index": cid - 1,
                "xyz": xyz.decode(),
                "charge": r["charge"],
                "multiplicity": r["multiplicity"],
            }
            state = state_hash(inputs)
            check(state == ev["state_sha256"], f"Single-point input mismatch {cid}")
            lines = xyz.decode().splitlines()
            check(len(lines) == 2 + int(lines[0]), f"XYZ size mismatch {cid}")
            check(
                sum(line.split()[0] == ev["metal"] for line in lines[2:]) == 1,
                f"Metal mismatch {cid}",
            )
            cases[cid] = {
                "case_id": cid,
                "source_index": ev["source_index"],
                "charge": r["charge"],
                "multiplicity": r["multiplicity"],
                **{
                    k: ev[k]
                    for k in ("source", "refcode", "pair_id", "spin_label", "metal", "metal_ox")
                },
                "reference_status": r["reference_status"],
                "molecule": r["molecule"],
                "issues": as_json(ev["issues"]),
                "reference_reason": r["reference_reason"],
                "xyz_sha256": hashlib.sha256(xyz).hexdigest(),
                "wbo_sha256": ev.get("wbo_sha256"),
                "state_sha256": state,
                "reference_sha256": r["reference_sha256"],
            }
    check(set(cases) == set(range(1, COUNT + 1)), "Unexpected source IDs")
    dump(out / "cases.csv", list(cases.values()))
    return cases, meta


def export_results(folder, out, method, cases):
    dbpath = folder / (method + ".sqlite")
    provenance = method + "-provenance.json"
    shutil.copyfile(folder / provenance, out / provenance)
    rows = []
    with dbread(dbpath) as db:
        for r in db.execute("select * from results order by case_id"):
            d = json.loads(zlib.decompress(r["detail"]))
            i = r["case_id"]
            label = f"{method}/{i}"
            ranked = method in RANKED
            for key in ["method_ms", "status", "decision"] + (
                ["candidate_count", "first_hit"] if ranked else []
            ):
                check(r[key] == d.get(key), f"{label} inconsistent {key}")
            if ranked:
                n = r["candidate_count"]
                hit = r["first_hit"]
            else:
                # Workers interrupted before the adapter returns have no graph field.
                check(
                    type(d.get("graph_returned")) is bool
                    or (
                        d.get("graph_returned") is None
                        and r["status"] in ("error", "crash", "timeout")
                        and r["decision"] is None
                    ),
                    f"{label} graph flag",
                )
                n = int(bool(d.get("graph_returned")))
                hit = 1 if r["decision"] == "equivalent" else None
            rows.append(
                dict(
                    **{k: cases[i][k] for k in KEYS},
                    method=method,
                    metal_charge=d.get("metal_charge"),
                    metal_radicals=d.get("metal_radicals"),
                    status=r["status"],
                    method_ms=r["method_ms"],
                    graph_returned=int(n > 0),
                    candidate_count=n,
                    first_hit=hit,
                    decision=r["decision"],
                    rank_decisions=as_json(d.get("rank_decisions", [])),
                    interrupted_phase=d.get("interrupted_phase"),
                    comparison_reason=d.get("comparison_reason"),
                    error=d.get("error"),
                    upstream_entry=d.get("upstream_entry"),
                    predicted_smiles=d.get("predicted_smiles"),
                    diagnostics=as_json(d.get("diagnostics")),
                )
            )
    check(len(rows) == COUNT, f"{method} only {len(rows)} records")
    dump(out / (method + ".csv"), rows)
    return sha(dbpath)


def validate(row, method, case):
    where = f"{method}/{case['case_id']}"
    check(
        row["method"] == method and all(row[k] == case[k] for k in KEYS), f"{where} label mismatch"
    )
    check(
        row["status"] in ("ok", "error", "timeout", "crash"), f"{where} skipped or invalid status"
    )
    if row["method_ms"]:
        ms = float(row["method_ms"])
        check(math.isfinite(ms) and 0 <= ms <= 10000, f"{where} invalid timing")
    else:
        check(row["status"] in ("crash", "timeout"), f"{where} missing time")
    ranked = method in RANKED
    n = int(row["candidate_count"])
    check(
        0 <= n <= (10 if ranked else 1) and int(row["graph_returned"]) == int(n > 0),
        f"{where} graph count",
    )
    for key in ("metal_charge", "metal_radicals"):
        if row[key]:
            value = int(row[key])
            check(n > 0 and (key == "metal_charge" or value >= 0), f"{where} invalid {key}")
    valid = case["reference_status"] == "valid"
    hit = int(row["first_hit"] or 0)
    d = row["decision"]
    check(
        (d in DECISIONS if valid and n else d == ""),
        f"{where} decision outside eligible predictions",
    )
    check(0 <= hit <= n and bool(hit) == (d == "equivalent"), f"{where} first hit")
    details = json.loads(row["rank_decisions"])
    check(
        isinstance(details, list) and len(details) == ((hit or n) if ranked and valid else 0),
        f"{where} wrong comparison count",
    )
    if details:
        ds = [a["decision"] for a in details]
        check(
            all(v in DECISIONS for v in ds) and "equivalent" not in ds[:-1],
            f"{where} invalid rank decisions",
        )
        final = (
            "equivalent"
            if ds[-1] == "equivalent"
            else "inconclusive"
            if "inconclusive" in ds
            else "not_equivalent"
        )
        check(d == final, f"{where} inconsistent decision")
    phase = row["interrupted_phase"]
    if row["status"] == "timeout":
        check(phase in ("method", "input"), f"{where} unknown timeout phase")
        if phase == "method":
            check(float(row["method_ms"]) == 10000, f"{where} timeout not capped")
    return sum(a.get("status") == "timeout" for a in details) + int(
        phase == "comparison" and "timed out" in row["error"]
    )


def quantile(times, p):
    if not times:
        return ""
    x = (len(times) - 1) * p / 100
    a = int(x)
    return round(times[a] + (x - a) * (times[math.ceil(x)] - times[a]), 6)


def percent(n, total):
    return round(100 * n / total, 6) if total else ""


def stats(group, method, rows):
    valid = [r for r in rows if r["reference_status"] == "valid"]
    graphs = sum(int(r["graph_returned"]) for r in rows)
    times = sorted(float(r["method_ms"]) for r in rows if r["method_ms"])
    timeout = [r for r in rows if r["status"] == "timeout" and r["interrupted_phase"] == "method"]
    decisions = Counter(r["decision"] for r in valid)
    summary = {
        "group": group,
        "method": method,
        "attempted": len(rows),
        "graph_returned": graphs,
        "no_graph": len(rows) - graphs,
        "timeout": len(timeout),
        "coverage_percent": percent(graphs, len(rows)),
        "p50_ms": quantile(times, 50),
        "p95_ms": quantile(times, 95),
        "valid": len(valid),
        "unresolved": len(rows) - len(valid),
        "valid_no_graph": decisions[""],
        "equivalent": decisions["equivalent"],
        "not_equivalent": decisions["not_equivalent"],
        "inconclusive": decisions["inconclusive"],
        "timed": len(times),
        "timeout_with_graph": sum(int(r["graph_returned"]) for r in timeout),
        "comparison_timeouts": sum(r["comparison_timeouts"] for r in rows),
        "input_timeouts": sum(
            r["status"] == "timeout" and r["interrupted_phase"] == "input" for r in rows
        ),
        "errors": sum(r["status"] == "error" for r in rows),
        "crashes": sum(r["status"] == "crash" for r in rows),
    }
    for field, target in (
        ("metal_charge", lambda r: int(r["metal_ox"])),
        ("metal_radicals", lambda r: int(r["multiplicity"]) - 1),
    ):
        measured = [r for r in rows if r[field] != ""]
        agreements = sum(int(r[field]) == target(r) for r in measured)
        summary[field + "_measured"] = len(measured)
        summary[field + "_coverage_percent"] = percent(len(measured), len(rows))
        summary[field + "_matches"] = agreements if measured else ""
        summary[field + "_percent_measured"] = percent(agreements, len(measured))
        summary[field + "_percent_all"] = percent(agreements, len(rows)) if measured else ""

    # Each molecule has exactly two geometries. Count a pair once, when both
    # references are eligible, even if either prediction failed to return a graph.
    pairs = defaultdict(list)
    for r in valid:
        pairs[r["molecule"]].append(int(r["first_hit"] or 0))
    full_pairs = [ranks for ranks in pairs.values() if len(ranks) == 2]
    summary["pairs"] = len(rows) // 2
    summary["valid_pairs"] = len(full_pairs)
    for k in (1, 3, 5, 10):
        enabled = k == 1 or method in RANKED
        hits = sum(0 < int(r["first_hit"] or 0) <= k for r in valid)
        summary[f"hits_at_{k}"] = hits if enabled else ""
        summary[f"percent_at_{k}"] = percent(hits, len(valid)) if enabled else ""
        paired_hits = sum(0 < a <= k and 0 < b <= k for a, b in full_pairs)
        summary[f"paired_hits_at_{k}"] = paired_hits if enabled else ""
        summary[f"paired_percent_at_{k}"] = percent(paired_hits, len(full_pairs)) if enabled else ""
    return summary


def validate_cases(source, cases):
    check(
        len(cases) == COUNT and source["complete"] and source["cases"] == COUNT,
        "Incomplete case list",
    )
    check(source["dataset"] == "spin-wbo", "Unexpected dataset")
    check(Counter(c["source"] for c in cases) == SOURCE_SIZES, "Unexpected source sizes")
    check(len({(c["source"], c["refcode"]) for c in cases}) == COUNT, "Duplicate source IDs")
    pairs = defaultdict(dict)
    for i, c in enumerate(cases):
        check(
            int(c["case_id"]) == i + 1
            and int(c["source_index"]) == i
            and c["molecule"] == c["source"] + ":" + c["pair_id"],
            f"Case ID {i}",
        )
        check(c["metal"] in ("Cr", "Mn", "Fe", "Co") and c["metal_ox"] in ("2", "3"), f"Metal {i}")
        # The published low/high labels for these sources are fixed by
        # the element and oxidation state, including the Cr(III) doublets.
        d_count = {"Cr": 6, "Mn": 7, "Fe": 8, "Co": 9}[c["metal"]] - int(c["metal_ox"])
        expected = {"ls": 1 + d_count % 2, "hs": 6 - abs(5 - d_count)}
        check(int(c["multiplicity"]) == expected.get(c["spin_label"]), f"Spin {i}")
        states = pairs[c["molecule"]]
        check(c["spin_label"] not in states, f"Duplicate state {i}")
        states[c["spin_label"]] = c
        check(c["reference_status"] in ("valid", "unresolved"), f"Unknown status {i}")
        check(
            bool(json.loads(c["issues"])) == (c["reference_status"] == "unresolved")
            and bool(c["reference_sha256"]) == (c["reference_status"] == "valid"),
            f"Reference issues {i}",
        )
    check(len(pairs) == source["molecules"] == COUNT // 2, "Molecule count")
    for molecule, states in pairs.items():
        check(
            set(states) == {"ls", "hs"}
            and all(states["ls"][k] == states["hs"][k] for k in ("metal", "metal_ox", "charge")),
            f"Bad pair {molecule}",
        )
    check(
        dict(Counter(c["reference_status"] for c in cases))
        == {k: v for k, v in source["reference_statuses"].items() if v},
        "Reference totals",
    )


def calculate(root):
    manifest = json.loads((root / "manifest.json").read_text())
    source = manifest["source"]
    cases = load(root / "cases.csv")
    validate_cases(source, cases)
    check(set(manifest["results_sha256"]) == set(METHODS), "Incomplete method list")
    table = []
    for method in METHODS:
        p = json.loads((root / f"{method}-provenance.json").read_text())
        check(
            p["method"] == method
            and p["source"] == source
            and p["case_store_sha256"] == manifest["input_sha256"],
            f"{method} mismatched source",
        )
        check(p.get("top_k") == (10 if method in RANKED else None), f"{method} invalid mode")
        check(
            p["timeout_seconds"] == 10 and p["comparison_timeout_seconds"] == 5,
            f"{method} timeouts",
        )
        check(
            p["comparison_policy"]
            == {**source["comparison_policy"], "comparison_timeout_seconds": 5},
            f"{method} comparison policy",
        )
        rows = load(root / (method + ".csv"))
        check(len(rows) == COUNT, f"{method} incomplete data")
        groups = {name: [] for name in GROUPS}
        for r, c in zip(rows, cases):
            r["comparison_timeouts"] = validate(r, method, c)
            groups["all"].append(r)
            groups[c["source"]].append(r)
        table.extend(stats(group, method, group_rows) for group, group_rows in groups.items())
    return sorted(table, key=lambda s: (GROUPS.index(s["group"]), METHODS.index(s["method"])))


def verify(root):
    required = {"manifest.json", "cases.csv", "summary.csv", "verify.py", "README.md"}
    for method in METHODS:
        required.update({method + ".csv", method + "-provenance.json"})
    for line in (root / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        check(name in required and sha(root / name) == digest, f"Checksum mismatch {name}")
        required.remove(name)
    check(not required, f"Incomplete checksum list {sorted(required)}")
    expected = [{k: str(v) for k, v in r.items()} for r in calculate(root)]
    check(load(root / "summary.csv") == expected, "Summary differs from individual observations")
    print(
        f"Verified {COUNT * len(METHODS):,} attempts across {len(METHODS)} methods and {len(expected)} summary rows."
    )


README = """# Octa-MK and Duan molecular graph reconstruction

The [TMC-SpinPairs collection](https://github.com/gentle1999/TMC-SpinPairs) publishes the corrected reference graphs and exclusion records. This comparison covers 3,612 optimized geometries from [Octa-MK](https://archive.materialscloud.org/records/6y3x4-np254) and 2,940 from [Duan et al.](https://doi.org/10.1021/jacsau.2c00547.s001). The original data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), respectively. Each source contributes complete pairs of assigned spin states. A higher multiplicity label does not establish the experimental ground state.

Run `python3 verify.py` in this directory with Python 3.10 or later. It checks file digests, case alignment, graph counts, reference eligibility, rank comparisons and all summary values from recorded decisions. To repeat the export, use `python3 verify.py cases.sqlite raw output` with an empty output directory and the original databases and provenance files.

## Reading summary.csv

Each method has one row per source and one combined row (`all`). Each source stays intact. The combined percentages pool counts across both sources. There are 6,552 geometries and 3,276 molecules. The primary unit is a geometry.

- `coverage_percent` measures the fraction of all attempted geometries returning at least one graph. A reconstruction timeout can still deliver a partial result. `timeout_with_graph` counts such cases. Comparison timeouts count individual comparisons. Timing quantiles use linear interpolation over all timed calls, including failures.
- `percent_at_k` uses every geometry with a valid reference as the denominator, including missing predictions. Only equivalent decisions count as hits. At the largest cutoff, `equivalent`, `not_equivalent`, `inconclusive` and `valid_no_graph` partition this denominator. No decision is assigned for unresolved references.
- `paired_percent_at_k` measures the fraction of `valid_pairs` with both references matched by rank k. A molecule enters this denominator only if both references passed curation. A missing prediction fails the pair. The single-graph methods have empty cells above rank one. Empty denominators produce blank percentages.
- `metal_charge` and `metal_radicals` describe the first delivered graph only. The former compares the metal atom's RDKit `GetFormalCharge()` with the source oxidation state. The latter compares the explicit atom property `MOLGR_METAL_UNPAIRED_ELECTRONS` with multiplicity minus one. Some methods omit this property. An absent value is unknown and remains blank, distinct from an explicit zero. This diagnostic describes the output convention and cannot establish local spin.
- For both metal diagnostics, `_measured` counts readable labels across all inputs, including unresolved references. The suffix `_coverage_percent` gives their fraction of all attempts. The suffixes `_percent_measured` and `_percent_all` give agreement over readable labels and all attempts respectively. If no labels are available, both percentages and the match count remain blank.

The zero-based source index runs through the combined input store. Each method CSV uses the same one-based case IDs as `cases.csv`. The source and pair ID identify a molecule. Each provenance JSON records the input digest, time limits, runtime and scoring policy.
"""


def export(src, results, output):
    check(
        not output.exists() or (output.is_dir() and not any(output.iterdir())),
        "Choose a new or empty output directory",
    )
    output.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "output"
        stage.mkdir()
        cases, meta = export_cases(src, stage)
        manifest = {"input_sha256": sha(src), "source": meta, "results_sha256": {}}
        for method in METHODS:
            manifest["results_sha256"][method] = export_results(results, stage, method, cases)
        (stage / "manifest.json").write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
        )
        (stage / "README.md").write_text(README)
        shutil.copyfile(__file__, stage / "verify.py")
        dump(stage / "summary.csv", calculate(stage))
        (stage / "SHA256SUMS").write_text(
            "".join(f"{sha(p)}  {p.name}\n" for p in sorted(stage.iterdir()))
        )
        verify(stage)
        stage.rename(output)


if __name__ == "__main__":
    if len(sys.argv) == 1 and Path(__file__).name == "verify.py":
        verify(Path(__file__).resolve().parent)
    else:
        p = argparse.ArgumentParser(description=__doc__)
        for name in ("cases", "results", "output"):
            p.add_argument(name, type=Path)
        args = p.parse_args()
        export(args.cases, args.results, args.output)
