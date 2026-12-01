"""Render the README grid from the prepared tmQMg-Corrected benchmark case.

From the repository root, in the full benchmark environment with rdkit-dof::
    python -m scripts.render_jegloa_grid
"""

from __future__ import annotations

import sqlite3
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit_dof import DofDrawSettings, MolsToGridDofImage

from benchmarks.dataset_xyz_benchmark.comparison import compare_output, native_reference

# Load the benchmark registry before Open Babel and MolGR native modules.
from benchmarks.dataset_xyz_benchmark.run import get_method_registry, reconstruction_input
from benchmarks.smiles_xyz_benchmark.methods.postprocess import remove_hs_without_sanitize


ROOT = Path(__file__).resolve().parents[1]
CASES = ROOT / ".local/datasets/benchmark-cases/tmqmg-corrected.sqlite"
PANELS = (
    ("molgr_cpp", "MolGR (C++)", "equivalent", "Reference match"),
    ("molgr_fallback", "MolGR (Python)", "equivalent", "Reference match"),
    ("xyz2mol_tm", "xyz2mol_tm (Huckel)", "not_equivalent", "Detached methyl group"),
    ("openbabel_read_xyz", "Open Babel", "not_equivalent", "Reference mismatch"),
    ("xyzgraph_cheminf_full", "xyzgraph (cheminf)", "not_equivalent", "Reference mismatch"),
    (
        "rdkit_determine_bonds",
        "RDKit DetermineBonds",
        "not_equivalent",
        "Error: intermediate graph",
    ),
    ("cell2mol_v2", "cell2mol v2", None, "No molecule returned"),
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


def run_with_display_graph(method, case):
    """Observe the explicit-H graph before the adapter serializes it for scoring."""
    from xyz2mol_tm.huckel_to_smiles.xyz2mol_tmc import get_tmc_mol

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
    with sqlite3.connect(f"{CASES.as_uri()}?mode=ro", uri=True) as db:
        xyz, charge, spin, native, digest = db.execute(
            "SELECT xyz, charge, multiplicity, reference_native, reference_sha256 "
            "FROM cases WHERE molecule = 'JEGLOA' AND reference_status = 'valid'"
        ).fetchone()

    reference = native_reference(native, digest)
    case = reconstruction_input(zlib.decompress(xyz).decode(), charge, spin)
    methods = {method.method_id: method for method in get_method_registry()}
    xyz_atoms = Chem.MolFromXYZBlock(case["xyz_block"])
    verify_geometry(reference, xyz_atoms)
    molecules = []
    legends = []
    for method_id, name, expected, label in PANELS:
        result, graph = run_with_display_graph(methods[method_id], case)
        comparison = compare_output(
            {"reference_status": "valid", "ground_truth_rdmol": reference},
            result,
            max_resonance=100_000,
        )
        expected_status = "error" if method_id in ("rdkit_determine_bonds", "cell2mol_v2") else "ok"
        if (result.status, comparison.get("decision")) != (expected_status, expected):
            raise ValueError(f"{name}: {result.error or comparison}")
        if (result.rdkit_mol is None) != (expected is None):
            raise ValueError(f"{name}: unexpected graph availability")
        if graph is not None:
            verify_geometry(graph, xyz_atoms)
            molecules.append(graph)
            legends.append(f"{name}\n{label}")

    ns = "http://www.w3.org/2000/svg"
    ET.register_namespace("", ns)
    grid = ET.Element(f"{{{ns}}}svg", width="1380", height="616", viewBox="0 0 1380 616")
    ET.SubElement(grid, f"{{{ns}}}rect", width="1380", height="616", fill="white")
    ref_panel = draw_grid([reference], ["tmQMg-Corrected\nReference graph"], 1)
    ref_panel.set("y", "142")
    grid.append(ref_panel)
    ET.SubElement(
        grid,
        f"{{{ns}}}line",
        x1="345",
        x2="345",
        y1="12",
        y2="604",
        stroke="#8a989f",
        attrib={"stroke-width": "2"},
    )
    methods_grid = draw_grid(molecules, legends, 3)
    methods_grid.set("x", "358")
    grid.append(methods_grid)
    ET.SubElement(
        grid,
        f"{{{ns}}}text",
        x="868",
        y="595",
        fill="#374151",
        attrib={"font-family": "sans-serif", "font-size": "21", "text-anchor": "middle"},
    ).text = "cell2mol v2  ·  No molecule returned"
    ET.ElementTree(grid).write(ROOT / "docs/assets/jegloa-grid.svg", encoding="utf-8")


if __name__ == "__main__":
    main()
