"""Exercise offline export, paired denominators and integrity checks with synthetic records."""

import hashlib
import json
import sqlite3
import zlib

import pytest

from benchmarks.dataset_xyz_benchmark import spin_summary as report


@pytest.fixture
def stores(tmp_path, monkeypatch):
    # Use the same bare pair ID in each source. One molecule has no high-state reference.
    monkeypatch.setattr(report, "COUNT", 4)
    monkeypatch.setattr(report, "SOURCE_SIZES", {"Octa-MK": 2, "Duan": 2})
    monkeypatch.setattr(report, "METHODS", ("molgr_cpp", "tmc_lewisgen"))
    source = {
        "dataset": "spin-wbo",
        "cases": 4,
        "molecules": 2,
        "complete": True,
        "reference_statuses": {"valid": 3, "unresolved": 1},
        "comparison_policy": {"comparison_timeout_seconds": 5},
    }
    src = tmp_path / "cases.sqlite"
    raw = tmp_path / "raw"
    raw.mkdir()
    with sqlite3.connect(src) as db:
        db.executescript("""
            CREATE TABLE metadata(key TEXT, value TEXT);
            CREATE TABLE cases(id INTEGER, dataset TEXT, molecule TEXT, conformer TEXT,
                xyz BLOB, charge INTEGER, multiplicity INTEGER, evidence TEXT, reference_native BLOB,
                reference_sha256 TEXT, reference_status TEXT, reference_reason TEXT);
        """)
        db.execute("INSERT INTO metadata VALUES ('provenance', ?)", (json.dumps(source),))
        for i in range(4):
            name = "Octa-MK" if i < 2 else "Duan"
            state = "hs" if i % 2 else "ls"
            mult = 5 if i % 2 else 1
            xyz = f"1\nXYZ\nFe 0 {i} 0\n"
            ev = {
                "source": name,
                "refcode": f"test-{state}",
                "source_index": i,
                "spin_label": state,
                "metal": "Fe",
                "metal_ox": 2,
                "pair_id": "test",
                "issues": ["ambiguous"] if i == 3 else [],
                "state_sha256": report.state_hash(
                    {"index": i, "charge": 2, "multiplicity": mult, "xyz": xyz}
                ),
                "wbo_sha256": hashlib.sha256(b"example").hexdigest(),
            }
            ref = b"mock" if not ev["issues"] else None
            db.execute(
                "INSERT INTO cases VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    i + 1,
                    "spin-wbo",
                    name + ":test",
                    state,
                    zlib.compress(xyz.encode()),
                    2,
                    mult,
                    json.dumps(ev),
                    ref,
                    hashlib.sha256(ref).hexdigest() if ref else None,
                    "valid" if ref else "unresolved",
                    "",
                ),
            )
    for method in report.METHODS:
        ranked = method in report.RANKED
        provenance = {
            "method": method,
            "case_store_sha256": report.sha(src),
            "source": source,
            "timeout_seconds": 10,
            "comparison_timeout_seconds": 5,
            "comparison_policy": source["comparison_policy"],
        }
        if ranked:
            provenance["top_k"] = 10
        (raw / f"{method}-provenance.json").write_text(json.dumps(provenance))
        with sqlite3.connect(raw / f"{method}.sqlite") as db:
            db.execute("""CREATE TABLE results(case_id INTEGER, method_ms REAL, status TEXT,
                decision TEXT, detail BLOB, first_hit INTEGER, candidate_count INTEGER)""")
            for i in range(4):
                predictions = {
                    "method_ms": i + 1,
                    "status": "ok",
                    "decision": None if i == 3 else "equivalent",
                    "metal_charge": 0 if i == 1 else 2,
                    "metal_radicals": 4 if i % 2 else 0,
                }
                if i == 2:
                    predictions = {
                        "method_ms": 10000,
                        "status": "timeout",
                        "interrupted_phase": "method",
                        "decision": None,
                    }
                if ranked:
                    ranks = [
                        [{"decision": "equivalent"}],
                        [
                            {"status": "timeout", "decision": "inconclusive"},
                            {"decision": "equivalent"},
                        ],
                        [],
                        [],
                    ][i]
                    predictions.update(
                        first_hit=len(ranks) or None,
                        candidate_count=1 if i == 3 else len(ranks),
                        rank_decisions=ranks,
                    )
                else:
                    predictions["graph_returned"] = i != 2
                    predictions.pop("metal_radicals", None)
                db.execute(
                    "INSERT INTO results VALUES (?,?,?,?,?,?,?)",
                    (
                        i + 1,
                        predictions["method_ms"],
                        predictions["status"],
                        predictions["decision"],
                        zlib.compress(json.dumps(predictions).encode()),
                        predictions.get("first_hit"),
                        predictions.get("candidate_count"),
                    ),
                )
    return src, raw, tmp_path / "export"


def test_whole_sources_include_failures_and_require_both_references(stores):
    report.export(*stores)
    out = stores[2]
    groups = {(r["group"], r["method"]): r for r in report.load(out / "summary.csv")}
    assert set(groups) == {(g, m) for g in ("all", "Octa-MK", "Duan") for m in report.METHODS}
    all_rows = groups["all", "molgr_cpp"]
    assert all_rows["attempted"] == "4"
    assert all_rows["timed"] == "4" and all_rows["p50_ms"] == "3.0"
    assert all_rows["graph_returned"] == "3" and all_rows["timeout"] == "1"
    assert all_rows["comparison_timeouts"] == "1"
    assert all_rows["valid"] == "3" and all_rows["valid_no_graph"] == "1"
    assert all_rows["percent_at_1"] == "33.333333" and all_rows["percent_at_10"] == "66.666667"
    assert all_rows["metal_charge_measured"] == "3" and all_rows["metal_charge_matches"] == "2"
    assert all_rows["metal_charge_percent_measured"] == "66.666667"
    assert all_rows["metal_radicals_matches"] == "3"
    assert all_rows["metal_radicals_percent_all"] == "75.0"
    assert all_rows["pairs"] == "2" and all_rows["valid_pairs"] == "1"
    assert all_rows["paired_hits_at_1"] == "0" and all_rows["paired_hits_at_3"] == "1"
    assert groups["Duan", "molgr_cpp"]["valid_pairs"] == "0"
    assert groups["Duan", "molgr_cpp"]["paired_percent_at_1"] == ""
    assert groups["Octa-MK", "tmc_lewisgen"]["paired_percent_at_1"] == "100.0"
    assert groups["Octa-MK", "tmc_lewisgen"]["paired_percent_at_10"] == ""
    without_spins = groups["all", "tmc_lewisgen"]
    assert without_spins["metal_radicals_measured"] == "0"
    assert without_spins["metal_radicals_coverage_percent"] == "0.0"
    assert without_spins["metal_radicals_matches"] == ""
    assert without_spins["metal_radicals_percent_measured"] == ""
    assert without_spins["metal_radicals_percent_all"] == ""
    assert all(not r["metal_radicals"] for r in report.load(out / "tmc_lewisgen.csv"))
    with pytest.raises(ValueError, match="empty output"):
        report.export(*stores)


def test_hashes_and_recomputed_statistics_are_checked_separately(stores):
    report.export(*stores)
    out = stores[2]
    path = out / "summary.csv"
    digest = report.sha(path)
    rows = report.load(path)
    rows[0]["paired_hits_at_1"] = "1"
    report.dump(path, rows)
    with pytest.raises(ValueError, match="Checksum mismatch summary"):
        report.verify(out)
    hashes = out / "SHA256SUMS"
    hashes.write_text(hashes.read_text().replace(digest, report.sha(path)))
    with pytest.raises(ValueError, match="Summary differs"):
        report.verify(out)


def test_mislabeled_single_point_rejected_before_export(stores):
    with sqlite3.connect(stores[0]) as db:
        db.execute("UPDATE cases SET charge=3 WHERE id=2")
    with pytest.raises(ValueError, match="Single-point input mismatch"):
        report.export(*stores)
    assert not stores[2].exists()


def test_no_decision_without_reference_and_no_duplicates(stores):
    report.export(*stores)
    out = stores[2]
    observations = report.load(out / "tmc_lewisgen.csv")
    observations[-1].update(decision="equivalent", first_hit="1")
    report.dump(out / "tmc_lewisgen.csv", observations)
    with pytest.raises(ValueError, match="outside eligible predictions"):
        report.calculate(out)
    cases = report.load(out / "cases.csv")
    cases[1].update(spin_label="ls", multiplicity="1")
    report.dump(out / "cases.csv", cases)
    with pytest.raises(ValueError, match="Duplicate state"):
        report.calculate(out)
