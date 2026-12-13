"""Exercise archive integrity and case selection without loading chemistry packages."""

import json
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

from scripts import archive_benchmark as archive


def test_archive_index_keeps_spin_timing_cases_and_drops_exclusions(tmp_path):
    source = tmp_path / "cases.sqlite"
    with closing(sqlite3.connect(source)) as db:
        db.execute(
            "CREATE TABLE cases (id, molecule, conformer, charge, multiplicity, reference_status, evidence)"
        )
        db.executemany(
            "INSERT INTO cases VALUES (?,?,?,?,?,?,?)",
            [
                (2, "pair,1", "hs", 2, 5, "unresolved", json.dumps({"source": "Duan"})),
                (1, "pair,1", "ls", 2, 1, "valid", json.dumps({"source": "Duan"})),
                (3, "other", "ls", 2, 1, "excluded", None),
            ],
        )
        db.commit()
    target = tmp_path / "cases.csv"
    archive.case_index(source, target, "spin")
    rows = archive.read_csv(target)
    assert [(r["case_id"], r["dataset"], r["reference_status"]) for r in rows] == [
        ("1", "Duan", "valid"),
        ("2", "Duan", "unresolved"),
    ]
    assert rows[0]["molecule"] == "pair,1"
    archive.case_index(source, target, "tmqmg-corrected")
    assert [r["case_id"] for r in archive.read_csv(target)] == ["1"]


def test_archive_rejects_changed_member(tmp_path):
    data = tmp_path / "summary.csv"
    data.write_text("eligible\n566540\n")
    hashes = tmp_path / "SHA256SUMS"
    hashes.write_text(f"{archive.sha(data)}  summary.csv\n")
    archive.check_hashes(hashes, tmp_path)
    data.write_text("eligible\n566800\n")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        archive.check_hashes(hashes, tmp_path)


def test_archive_user_instructions_match_release_manifest():
    root = Path(__file__).resolve().parents[1]
    manifest = archive.read_csv(root / "benchmarks/versions.csv")
    commits = {r["commit"] for r in manifest if r["distribution"] == "molgr"}
    assert len(commits) == 1
    filename = f"molgr-benchmark-{commits.pop()}.zip"
    sidecar = filename + ".sha256"
    digest, name = (root / "docs/benchmarks" / sidecar).read_text().strip().split("  ")
    assert name == filename
    assert len(bytes.fromhex(digest)) == 32
    for guide in (root / "benchmarks/dataset_xyz_benchmark").glob("README*.md"):
        text = guide.read_text(encoding="utf-8")
        assert sidecar in text
        assert f"asset={filename}" in text
