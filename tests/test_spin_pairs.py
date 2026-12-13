"""The public release supplies graph annotations separately from the XYZ inputs."""

import csv
import hashlib
import json
import sqlite3
import zlib

import pytest
from rdkit import Chem

from benchmarks.dataset_xyz_benchmark import spin_pairs
from benchmarks.dataset_xyz_benchmark.prepare import prepare
from benchmarks.dataset_xyz_benchmark.run import metal_labels


def sha(data):
    return hashlib.sha256(data).hexdigest()


@pytest.fixture
def release(tmp_path, monkeypatch):
    # Tiny synthetic stand-ins. The HS graph has a ligand radical, the LS graph does not.
    rows = []
    for section in ("co-dioxolene", "duan"):
        co = section == "co-dioxolene"
        xyz, metadata = [], []
        with Chem.SDWriter(str(tmp_path / f"{section}.sdf")) as writer:
            writer.SetForceV3000(True)
            for number, state in enumerate(("hs", "ls"), 1):
                high = state == "hs"
                split = co and high
                eligible = co or not high
                m = 5 if high else 1
                unpaired = 3 if split else m - 1
                key = f"{section}-{state}"
                row = {
                    "id": key,
                    "dataset": section,
                    "scope": "primary",
                    "spin_label": state,
                    "pair_id": "pair",
                    "charge": 1,
                    "multiplicity": m,
                    "metal": "Co",
                    "metal_ox": 2 if split else 3,
                    "metal_unpaired": unpaired,
                    "ligand_unpaired": int(split),
                    "benchmark": int(eligible),
                    "reason": "" if eligible else "ligand_valence",
                    "metadata": f"{section}.jsonl",
                    "input_row": number,
                    "sdf": f"{section}.sdf" if eligible else "",
                    "sdf_record": (number if co else 1) if eligible else "",
                    "source_license": "test",
                }
                rows.append(row)
                atoms = "Co 0 0 0\nO 2 0 0\nO 2 1 0\n"
                xyz.append(f"3\nid={key} charge=1 multiplicity={m}\n" + atoms)
                metadata.append(
                    json.dumps(
                        {
                            "id": key,
                            "benchmark": eligible,
                            "graph_source": "test",
                            "graph_sha256": key,
                            "calculation_xyz_sha256": sha(
                                ("3\nCartesian coordinates in angstrom\n" + atoms).encode()
                            ),
                            "gxtb": [] if co else [{"wbo_sha256": "test-wbo"}],
                        }
                    )
                )
                if not eligible:
                    continue
                mol = Chem.MolFromSmiles("[Co+2].[O-][O]" if split else "[Co+3].[O-][O-]")
                mol.GetAtomWithIdx(0).SetNumRadicalElectrons(0)
                mol.SetProp("CASE_ID", key)
                mol.SetProp("GRAPH_SHA256", key)
                mol.SetProp("METAL_XYZ_INDEX", "1")
                mol.SetProp("FORMAL_METAL_UNPAIRED", str(unpaired))
                writer.write(mol)
        (tmp_path / f"{section}.xyz").write_text("".join(xyz))
        (tmp_path / f"{section}.jsonl").write_text("\n".join(metadata) + "\n")
    # Neither a missing supplemental SDF nor a missing unselected section is needed.
    rows.append({**rows[0], "scope": "supplemental", "sdf": "22prime.sdf", "benchmark": 0})
    with (tmp_path / "index.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    digests = {f.name: sha(f.read_bytes()) for f in tmp_path.iterdir()}
    manifest = json.dumps({"sha256": digests}).encode()
    (tmp_path / "manifest.json").write_bytes(manifest)
    monkeypatch.setattr(spin_pairs, "MANIFEST_SHA256", sha(manifest))
    return tmp_path


def test_co_states_are_separate_from_seven_datasets(release):
    out = release / "co.sqlite"
    meta = prepare(release, out, "co-dioxolene")
    assert meta["cases"] == 2 and meta["molecules"] == 1
    assert meta["release"]["sections"] == ["co-dioxolene"]
    assert meta["release"]["revision"] == spin_pairs.REVISION
    assert meta["source_sha256"] == meta["release"]["manifest_sha256"]
    with sqlite3.connect(out) as db:
        low, high = db.execute("select conformer,reference_native,xyz from cases order by id")
    assert (low[0], high[0]) == ("ls", "hs")
    assert metal_labels(Chem.Mol(low[1])) == {"metal_charge": 3, "metal_radicals": 0}
    graph = Chem.Mol(high[1])
    assert metal_labels(graph) == {"metal_charge": 2, "metal_radicals": 3}
    assert graph.GetAtomWithIdx(2).GetNumRadicalElectrons() == 1
    assert zlib.decompress(high[2]).splitlines()[1] == b""


def test_excluded_geometry_keeps_its_position_but_no_graph(release):
    out = release / "spin.sqlite"
    meta = prepare(release, out, "spin-wbo")
    assert meta["reference_statuses"] == {"valid": 1, "unresolved": 1}
    assert meta["measure_unresolved"] and meta["comparison_policy_locked"]
    with sqlite3.connect(out) as db:
        low, high = db.execute(
            "select molecule,conformer,reference_native,evidence from cases order by id"
        )
    assert low[:2] == ("Duan:pair", "ls") and low[2]
    assert high[:3] == ("Duan:pair", "hs", None)
    ev = json.loads(high[3])
    assert ev["issues"] == ["ligand_valence"] and ev["source_index"] == 1
    assert ev["wbo_sha256"] == "test-wbo"


@pytest.mark.parametrize(
    "name", ["manifest.json", "index.csv", "duan.xyz", "duan.sdf", "duan.jsonl"]
)
def test_corruption_detected_before_creating_store(release, name):
    (release / name).write_bytes(b"changed")
    out = release / "spin.sqlite"
    with pytest.raises(ValueError, match="checksum mismatch"):
        prepare(release, out, "spin-wbo")
    assert not out.exists()


def test_only_complete_datasets_and_pairs(release):
    with pytest.raises(ValueError, match="complete"):
        prepare(release, release / "pilot.sqlite", "spin-wbo", limit_molecules=1)
    with (release / "index.csv").open() as stream:
        rows = list(csv.DictReader(stream))[:2]
    rows[1]["pair_id"] = "different"
    with pytest.raises(ValueError, match="Incomplete spin pair"):
        list(spin_pairs.cases(release, "co-dioxolene", rows))


def test_only_the_redox_series_allows_different_metal_charges(release):
    with (release / "index.csv").open() as stream:
        duan = [r for r in csv.DictReader(stream) if r["dataset"] == "duan"]
    duan[0]["metal_ox"] = "2"
    with pytest.raises(ValueError, match="Inconsistent spin pair"):
        list(spin_pairs.cases(release, "spin-wbo", duan))
