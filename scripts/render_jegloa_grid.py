"""Render the README grid from the prepared tmQMg-Corrected benchmark case.

See docs/assets/README.md for the two environments used to render the grid.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import numpy as np
from rdkit import Chem

from benchmarks.dataset_xyz_benchmark.comparison import compare_output, native_reference

# Load the benchmark registry before Open Babel and MolGR native modules.
from benchmarks.dataset_xyz_benchmark.run import get_method_registry, reconstruction_input
from benchmarks.smiles_xyz_benchmark.methods.base import MethodRunOutput
from benchmarks.smiles_xyz_benchmark.methods.cell2mol_v2 import REVISION, TAG, provenance
from benchmarks.smiles_xyz_benchmark.methods.postprocess import remove_hs_without_sanitize


ROOT = Path(__file__).resolve().parents[1]
CASES = ROOT / ".local/datasets/benchmark-cases/tmqmg-corrected.sqlite"
PREPARED = ROOT / ".local/reports/jegloa"
PANELS = (
    ("molgr_cpp", "MolGR (C++)", "equivalent", "Reference match"),
    ("molgr_fallback", "MolGR (Python)", "equivalent", "Reference match"),
    ("cell2mol_v2", "cell2mol", "equivalent", "Reference match"),
    ("tmc_lewisgen", "TMC-LewisGen", "equivalent", "Match after projection"),
    ("xyz2mol_tm", "xyz2mol_tm (Huckel)", "not_equivalent", "Detached methyl group"),
    ("yarp", "YARP", "not_equivalent", "Ru formal charge: 0"),
    ("openbabel_read_xyz", "Open Babel", "not_equivalent", "Reference mismatch"),
    ("xyzgraph_cheminf_full", "xyzgraph (cheminf)", "not_equivalent", "Reference mismatch"),
    (
        "rdkit_determine_bonds",
        "RDKit DetermineBonds",
        "not_equivalent",
        "Error: intermediate graph",
    ),
    ("arc_perceive", "ARC", None, "No molecule returned"),
)


def display_copy(mol):
    # Project the six ligands around Ru from a common oblique angle.
    if mol is None or not mol.GetNumConformers():
        return mol
    copy = Chem.Mol(mol)
    z = np.array([-3, 3, 5]) / np.sqrt(43)
    x = np.array([-1, -1, 0]) / np.sqrt(2)
    axes = np.column_stack((x, np.cross(z, x), z))
    conf = copy.GetConformer()
    for i, point in enumerate(conf.GetPositions() @ axes):
        conf.SetAtomPosition(i, point)
    return copy


def export_result(method_id, case, folder):
    """Allow a separate Python environment for the RC1 and ARC adapters."""
    method = get_method_registry((method_id,))[0]
    meta = provenance() if method_id == "cell2mol_v2" else {}
    result = method.run(case)
    record = {
        "method": method_id,
        "input": hashlib.sha256(json.dumps(case, sort_keys=True).encode()).hexdigest(),
        "source": meta,
        "status": result.status,
        "error": result.error,
        "graph": result.rdkit_mol.ToBinary().hex() if result.rdkit_mol is not None else None,
        "smiles": result.predicted_smiles,
    }
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{method_id}.json").write_text(json.dumps(record, indent=2) + "\n")


def load_result(folder, method_id, case):
    data = json.loads((folder / f"{method_id}.json").read_text())
    fingerprint = hashlib.sha256(json.dumps(case, sort_keys=True).encode()).hexdigest()
    if data["method"] != method_id or data["input"] != fingerprint:
        raise ValueError(f"Stale JEGLOA result for {method_id}")
    if method_id == "cell2mol_v2" and data["source"].get("revision") != REVISION:
        raise ValueError(f"Expected cell2mol {TAG}")
    return MethodRunOutput(
        status=data["status"],
        error=data["error"],
        rdkit_mol=Chem.Mol(bytes.fromhex(data["graph"])) if data["graph"] else None,
        predicted_smiles=data["smiles"],
    )


def restore_xyz(graph, xyz_atoms):
    if [a.GetAtomicNum() for a in graph.GetAtoms()] != [
        a.GetAtomicNum() for a in xyz_atoms.GetAtoms()
    ]:
        raise ValueError("Output atom order differs from JEGLOA XYZ")
    copy = Chem.Mol(graph)
    copy.RemoveAllConformers()
    copy.AddConformer(xyz_atoms.GetConformer(), assignId=True)
    return copy


def run_with_display_graph(method_id, case, xyz_atoms, folder):
    """Observe the explicit-H graph before the adapter serializes it for scoring."""
    from xyz2mol_tm.huckel_to_smiles.xyz2mol_tmc import get_tmc_mol

    if method_id in ("cell2mol_v2", "arc_perceive"):
        result = load_result(folder, method_id, case)
        if method_id == "arc_perceive":
            if result.error != "ARC returned no molecule":
                raise ValueError(f"Unexpected ARC result: {result}")
            return result, None
        if (
            result.rdkit_mol is None
            or Chem.MolToSmiles(result.rdkit_mol) != result.predicted_smiles
        ):
            raise ValueError(f"Unexpected cell2mol result: {result}")
        return result, restore_xyz(result.rdkit_mol, xyz_atoms)

    method = get_method_registry((method_id,))[0]
    if method_id in ("yarp", "tmc_lewisgen"):
        result = method.run(case)
        if result.rdkit_mol is None:
            return result, None
        graph = restore_xyz(result.rdkit_mol, xyz_atoms)
        if method_id == "yarp" and [
            a.GetFormalCharge() for a in graph.GetAtoms() if a.GetSymbol() == "Ru"
        ] != [0]:
            raise ValueError("YARP Ru formal charge differs from the panel label")
        return result, graph

    graphs = []

    def capture(frame, event, value):
        if event != "return" or value is None:
            return
        if frame.f_code is remove_hs_without_sanitize.__code__:
            graphs.append(Chem.Mol(frame.f_locals["rdmol"]))
        elif frame.f_code is get_tmc_mol.__code__:
            # Final XYZ-indexed intermediate, before the Hückel SMILES round trip.
            graphs.append(frame.f_locals["emol"].GetMol())

    previous = sys.getprofile()
    sys.setprofile(capture)
    try:
        result = method.run(dict(case))
    finally:
        sys.setprofile(previous)
    if result.rdkit_mol is None:
        return result, None

    # Some upstream cleanups can change the graph after coordinates were dropped.
    # Require an exact explicit-H SMILES match to the returned chemistry.
    output = Chem.AddHs(result.rdkit_mol)
    for graph in reversed(graphs):
        graph.UpdatePropertyCache(strict=False)
        if Chem.MolToSmiles(graph) == Chem.MolToSmiles(output):
            return result, graph
    raise ValueError(f"{method.method_id}: cannot recover a coordinate-bearing output graph")


def verify_geometry(mol, xyz_atoms):
    def coordinates(g):
        return sorted(
            (atom.GetSymbol(), *np.round(position, 4))
            for atom, position in zip(g.GetAtoms(), g.GetConformer().GetPositions())
        )

    if [a.GetSymbol() for a in mol.GetAtoms()].count("H") != 6 or coordinates(mol) != coordinates(
        xyz_atoms
    ):
        raise ValueError("JEGLOA display must retain all 18 input atoms and their XYZ positions")


def draw_grid(molecules, legends, columns):
    from rdkit_dof import DofDrawSettings, MolsToGridDofImage

    svg = MolsToGridDofImage(
        [display_copy(mol) for mol in molecules],
        legends=legends,
        molsPerRow=columns,
        subImgSize=(340, 280),
        settings=DofDrawSettings(env_file=None, min_alpha=0.8),
        legendFontSize=19,
        legendFraction=0.20,
        prepareMolsBeforeDrawing=False,
        return_image=False,
    )
    return ET.fromstring(svg)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, default=CASES)
    parser.add_argument("--prepared", type=Path, default=PREPARED)
    parser.add_argument("--export", choices=("cell2mol_v2", "arc_perceive"))
    args = parser.parse_args()
    with sqlite3.connect(f"{args.cases.resolve().as_uri()}?mode=ro", uri=True) as db:
        xyz, charge, spin, native, digest = db.execute(
            "SELECT xyz, charge, multiplicity, reference_native, reference_sha256 "
            "FROM cases WHERE molecule = 'JEGLOA' AND reference_status = 'valid'"
        ).fetchone()

    reference = native_reference(native, digest)
    case = reconstruction_input(zlib.decompress(xyz).decode(), charge, spin)
    if args.export:
        export_result(args.export, case, args.prepared)
        return
    xyz_atoms = Chem.MolFromXYZBlock(case["xyz_block"])
    verify_geometry(reference, xyz_atoms)
    molecules = [reference]
    legends = ["tmQMg-Corrected\nReference graph"]
    no_graph = []
    for method_id, name, expected, label in PANELS:
        result, graph = run_with_display_graph(method_id, case, xyz_atoms, args.prepared)
        comparison = compare_output(
            {"reference_status": "valid", "ground_truth_rdmol": reference},
            result,
            max_resonance=100_000,
        )
        expected_status = (
            "error" if expected is None or method_id == "rdkit_determine_bonds" else "ok"
        )
        if (result.status, comparison.get("decision")) != (expected_status, expected):
            raise ValueError(f"{name}: {result.error or comparison}")
        if (result.rdkit_mol is None) != (expected is None):
            raise ValueError(f"{name}: unexpected graph availability")
        if graph is not None:
            verify_geometry(graph, xyz_atoms)
            molecules.append(graph)
            legends.append(f"{name}\n{label}")
        else:
            no_graph.append(name)

    ns = "http://www.w3.org/2000/svg"
    ET.register_namespace("", ns)
    if len(molecules) != 10 or no_graph != ["ARC"]:
        raise ValueError("JEGLOA panel coverage changed")
    grid = ET.Element(f"{{{ns}}}svg", width="1700", height="606", viewBox="0 0 1700 606")
    ET.SubElement(grid, f"{{{ns}}}rect", width="1700", height="606", fill="white")
    grid.append(draw_grid(molecules, legends, 5))
    ET.SubElement(
        grid,
        f"{{{ns}}}line",
        x1="340",
        x2="340",
        y1="12",
        y2="268",
        stroke="#8a989f",
        attrib={"stroke-width": "2"},
    )
    ET.SubElement(
        grid,
        f"{{{ns}}}text",
        x="850",
        y="591",
        fill="#374151",
        attrib={"font-family": "sans-serif", "font-size": "19", "text-anchor": "middle"},
    ).text = "ARC returned no molecule"
    ET.ElementTree(grid).write(ROOT / "docs/assets/jegloa-grid.svg", encoding="utf-8")


if __name__ == "__main__":
    main()
