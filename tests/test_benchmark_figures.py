"""Keep the two public tables and their emphasis in sync with structure counts."""

import hashlib
import os
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree

import pytest

from scripts import render_benchmark
from scripts.render_benchmark import GROUPS, best_values, read_csv, table_body, validate


ROOT = Path(__file__).resolve().parents[1]


def test_highlights_require_strict_gain_over_best_top_one():
    # One hit is invisible at the printed precision here. Compare integer counts.
    rows = [
        {
            "eligible": 500000,
            "hits_at_1": 490000,
            "hits_at_3": "",
            "hits_at_5": "",
            "hits_at_10": "",
        },
        {
            "eligible": 500000,
            "hits_at_1": 489990,
            "hits_at_3": 489999,
            "hits_at_5": 490000,
            "hits_at_10": 490001,
        },
    ]
    assert best_values(rows) == {1: 490000, 10: 490001}


def test_two_whole_dataset_figures():
    methods = {r["method"]: r["name"] for r in read_csv(ROOT / "benchmarks/versions.csv")}
    rows = read_csv(ROOT / "docs/benchmarks/summary.csv")
    data = validate(rows, methods)
    assert len(data) == 90
    for group, suffix, size in [
        ("singlets_only", "singlets", 305027),
        ("contains_non_singlets", "nonsinglets", 261513),
    ]:
        assert int(data[group, "molgr_cpp"]["eligible"]) == size
        for report in ("results.md", "results.zh-CN.md"):
            text = (ROOT / "docs/benchmarks" / report).read_text(encoding="utf-8")
            assert table_body(group, methods, data) in text
        tree = ElementTree.parse(ROOT / f"docs/assets/benchmark-{suffix}.svg")
        items = {e.get("id"): "".join(e.itertext()).strip() for e in tree.iter() if e.get("id")}
        highlights = set()
        for panel in (group, *GROUPS[group]):
            best = best_values([data[panel, m] for m in methods])
            for m, label in methods.items():
                row = data[panel, m]
                assert items[f"method-{panel}-{m}"] == label
                for k in (1, 3, 5, 10):
                    key = f"{panel}-{m}-top{k}"
                    hits = row[f"hits_at_{k}"]
                    expected = f"{100 * int(hits) / int(row['eligible']):.3f}" if hits else "-"
                    assert items["rate-" + key] == expected
                    if hits and int(hits) == best.get(k):
                        highlights.add("underline-" + key)
                for i, field in enumerate(("match", "no_match", "timeout")):
                    assert items[f"count-{panel}-{m}-{i}"] == f"{int(row[field]):,}"
                for p in (50, 95):
                    assert items[f"time-{panel}-{m}-p{p}"] == f"{float(row[f'p{p}_ms']):,.2f}"
        assert {s for s in items if s.startswith("underline-")} == highlights
        if group == "singlets_only":
            assert {s for s in highlights if "geom-qm9-" in s} == {
                "underline-geom-qm9-tmc_lewisgen-top1"
            }
    assert data["Duan", "molgr_python"]["timeout"] == "143"
    assert data["Duan", "molgr_python"]["all_timeout_no_graph"] == "149"

    tm = data["tmqmg-corrected", "molgr_cpp"]
    assert [int(tm[k]) for k in ("eligible", "hits_at_1", "hits_at_10")] == [71904, 69834, 71345]
    assert [
        sum(int(data[group, "molgr_cpp"][field]) for group in GROUPS)
        for field in ("attempted", "eligible", "hits_at_1", "hits_at_10")
    ] == [566800, 566540, 562881, 564544]


def test_pooled_results_and_readme_match_unified_run():
    tables = ROOT / "docs/benchmarks"
    groups = read_csv(tables / "summary.csv")
    pooled = read_csv(tables / "pooled.csv")
    assert len(pooled) == len({r["method"] for r in pooled}) == 10
    for row in pooled:
        parts = [r for r in groups if r["dataset"] in GROUPS and r["method"] == row["method"]]
        assert len(parts) == 2
        for key in (
            "eligible",
            "attempted",
            "timed",
            "timeout",
            "all_timeout_no_graph",
            "match",
            "no_match",
            "hits_at_1",
            "hits_at_3",
            "hits_at_5",
            "hits_at_10",
        ):
            assert int(row[key] or 0) == sum(int(r[key] or 0) for r in parts)
        for k in (1, 3, 5, 10):
            hits = row[f"hits_at_{k}"]
            pct = row[f"percent_at_{k}"]
            assert (pct == "") == (hits == "")
            if hits:
                assert float(pct) == pytest.approx(100 * int(hits) / int(row["eligible"]))
    cpp = next(r for r in pooled if r["method"] == "MolGR C++")
    assert cpp["all_timeout_no_graph"] == "0"
    assert [round(float(cpp[f"percent_at_{k}"]), 3) for k in (1, 10)] == [99.354, 99.648]
    assert [round(float(cpp[f"p{p}_ms"]), 2) for p in (50, 95)] == [2.46, 27.14]
    for suffix in (".md", ".zh-CN.md"):
        readme = (ROOT / ("README" + suffix)).read_text(encoding="utf-8")
        report = (tables / ("results" + suffix)).read_text(encoding="utf-8")
        intro = report.split("## ", 1)[0]
        assert "](pooled.csv)" in report
        for key in ("attempted", "eligible"):
            assert all(row[key] == cpp[key] for row in pooled)
            assert f"{int(cpp[key]):,}" in intro
            assert f"{int(cpp[key]):,}" in readme
        for row in groups:
            if row["dataset"] in GROUPS and row["method"] == "MolGR C++":
                for key in ("attempted", "eligible"):
                    assert f"{int(row[key]):,}" in readme
                for k in (1, 10):
                    assert f"{float(row[f'percent_at_{k}']):.3f}%" in readme


def test_rescore_uses_partial_candidates_and_rejects_stale_data(tmp_path, monkeypatch):
    path = tmp_path / "rescored.csv"
    path.write_text(
        "method,graphs,status,first_hit,ms\n"
        "ranked,1,ok,1,1.5\n"
        "ranked,3,timeout,3,10000\n"
        "ranked,0,timeout,,10000\n"
        "ranked,1,error,,2.0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unexpected tmQMg rescore"):
        render_benchmark.rescored_metrics(tmp_path, ["ranked"])
    monkeypatch.setattr(
        render_benchmark, "RESCORED_SHA256", hashlib.sha256(path.read_bytes()).hexdigest()
    )
    times, scores = render_benchmark.rescored_metrics(tmp_path, ["ranked"])
    assert times["ranked"] == [1.5, 10000, 10000, 2.0]
    assert scores["ranked"]["eligible"] == 4
    assert scores["ranked"]["timeout_no_graph"] == 1
    assert [scores["ranked"][f"hits_at_{k}"] for k in (1, 3, 5, 10)] == [1, 2, 2, 2]


def test_original_bundle_alone_cannot_replace_rescored_results(monkeypatch):
    monkeypatch.setattr("sys.argv", ["render_benchmark.py", "--from-bundle", "original"])
    with pytest.raises(SystemExit) as exc:
        render_benchmark.main()
    assert exc.value.code == 2


@pytest.mark.skipif(sys.platform != "linux", reason="Benchmark runner requires Linux CPU affinity")
def test_reproduction_script_invokes_all_tasks(tmp_path):
    """Record the script's CLI arguments without running any chemical calculations."""
    (tmp_path / "bin").mkdir()
    stub = tmp_path / "bin/python"
    stub.write_text('#!/bin/bash\necho "$PYTHONHASHSEED $*" >> "$CASES_DIR/calls"\n')
    stub.chmod(0o755)
    stores = {"geom-qm9", "geom-drugs", "borylxat", "tmqmg-corrected", "bde", "spin-wbo"}
    for store in stores:
        (tmp_path / f"{store}.sqlite").touch()
    env = dict(
        os.environ,
        BENCH_VENV_DIR=str(tmp_path),
        CASES_DIR=str(tmp_path),
        RESULTS_DIR=str(tmp_path / "out"),
        WORKERS="64",
    )
    subprocess.run(["bash", "scripts/run_benchmark.sh"], cwd=ROOT, env=env, check=True)
    calls = (tmp_path / "calls").read_text().splitlines()
    assert "benchmarks.check_environment" in calls[0]
    assert len(calls) == 121
    methods = {r["runner_id"] for r in read_csv(ROOT / "benchmarks/versions.csv")}
    observed = set()
    for run, report in zip(calls[1::2], calls[2::2]):
        assert run.startswith("0 -m benchmarks.dataset_xyz_benchmark.run ")
        assert "--workers 64 --timeout 10 --comparison-timeout 5" in run
        args = run.split()
        store = Path(args[args.index("--cases") + 1]).stem
        method = args[args.index("--method") + 1]
        assert ("--top-k 10" in run) == (method in render_benchmark.RANKED)
        out = tmp_path / "out" / ("spin" if store == "spin-wbo" else store) / method
        assert f"--out {out} " in run
        assert f"--results {out}/{method}.sqlite --out {out}/summary.json" in report
        observed.add((store, method))
    assert observed == {(store, method) for store in stores for method in methods}
