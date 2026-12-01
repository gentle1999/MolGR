"""Render the README comparison from a molecular fixture and MolGR output.

Run from the repository root after building the extension:
    uv run python scripts/render_readme_hero.py

All panels use rdkit-dof and the same XYZ coordinates. RDKit DetermineBonds
intermediate graphs are shown only after an observed failure, with clear labels.
No reference SMILES or hand-drawn bonds replace either algorithm output.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDetermineBonds
from rdkit_dof import MolToDofImage
from rdkit_dof.config import DofDrawSettings

from molgr.config import MolGRConfig
from molgr.interface import xyz_to_rdmol
from molgr.utils.equivalence import check_equivalence


ROOT = Path(__file__).resolve().parents[1]
SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)


def molecule_panel(mol: Chem.Mol, *, x: int, camera: np.ndarray | None = None) -> ET.Element:
    # Rotate copies for a shared camera view; preserve the actual input/output.
    display = Chem.Mol(mol)
    if camera is None:
        # Keep the Mo-N-N-Mo bridge horizontal.
        camera = np.array(
            [
                [-0.9658596286486117, 0.03502311421930651, 0.25668766861138137],
                [-0.2511290014713987, -0.36995122336607056, -0.8944664985061909],
                [0.06363491468323959, -0.9283907979942115, 0.3661162709207662],
            ]
        )
    assert np.allclose(camera.T @ camera, np.eye(3))
    positions = display.GetConformer().GetPositions()
    positions = (positions - positions.mean(axis=0)) @ camera
    for index, position in enumerate(positions):
        display.GetConformer().SetAtomPosition(index, position)

    # Use rdkit-dof's native atom labels, palette, and depth effect in all panels.
    svg = MolToDofImage(
        display,
        size=(600, 460),
        return_image=False,
        settings=DofDrawSettings(env_file=None),
        clearBackground=False,
        fixedScale=0.08,
        padding=0.05,
    )
    assert isinstance(svg, str)
    panel = ET.Element(f"{{{SVG_NS}}}g", {"transform": f"translate({x} 76)"})
    panel.extend(ET.fromstring(svg))
    return panel


def failed_rdkit_reconstruction(xyz: str, charge: int) -> tuple[Chem.Mol, str]:
    """Retain the actual in-place graph left by a failed DetermineBonds call."""
    partial = Chem.MolFromXYZBlock(xyz)
    assert partial is not None
    for atom in partial.GetAtoms():
        atom.SetNoImplicit(True)
    try:
        rdDetermineBonds.DetermineBonds(partial, charge=charge)
    except (IndexError, ValueError, RuntimeError) as exc:
        error = f"{type(exc).__name__}: {exc}"
    else:
        raise AssertionError("DetermineBonds now completes; review the comparison and labels.")
    assert partial.GetNumBonds() > 0
    assert all(b.GetBondType() == Chem.BondType.SINGLE for b in partial.GetBonds())
    partial.UpdatePropertyCache(strict=False)
    return partial, error


def comparison_row(
    atoms: Chem.Mol,
    molecule: Chem.Mol,
    partial: Chem.Mol,
    *,
    name: str,
    charge: int,
    multiplicity: int,
    offset: int = 0,
    camera: np.ndarray | None = None,
) -> ET.Element:
    row = ET.Element(f"{{{SVG_NS}}}g", {"transform": f"translate(0 {offset})"})
    labels = ET.SubElement(
        row,
        f"{{{SVG_NS}}}g",
        {"font-family": "DejaVu Sans, sans-serif", "text-anchor": "middle", "fill": "#243741"},
    )

    def label(x: int, y: int, value: str, *, color: str = "#73818a", size: int = 16) -> None:
        ET.SubElement(
            labels,
            f"{{{SVG_NS}}}text",
            {"x": str(x), "y": str(y), "font-size": str(size), "fill": color},
        ).text = value

    # Each algorithm starts from the middle XYZ; MolGR never consumes the RDKit result.
    label(700, 306, "RDKit", size=21)
    label(700, 360, "Charge only", size=14)
    label(700, 380, "Multiplicity not supported", size=12)
    label(1460, 306, "MolGR", color="#167c70", size=23)
    label(1460, 360, "charge + spin", size=14)
    for path, color in (
        ("M750 328H650 M659 321L647 328L659 335", "#8b969d"),
        ("M1410 328H1510 M1501 321L1513 328L1501 335", "#167c70"),
    ):
        ET.SubElement(
            labels,
            f"{{{SVG_NS}}}path",
            {"d": path, "stroke": color, "stroke-width": "2.5", "fill": "none"},
        )
    label(320, 556, "Bond-order assignment failed", color="#b45746", size=17)
    label(320, 581, f"{partial.GetNumBonds()} single bonds · intermediate only")
    label(1080, 556, f"{name} · {atoms.GetNumAtoms()} atoms", color="#243741", size=17)
    label(1080, 581, f"q = {charge} · 2S + 1 = {multiplicity}", color="#243741", size=17)
    label(1840, 556, "Reference graph matched", color="#167c70", size=17)
    datives = sum(b.GetBondType() == Chem.BondType.DATIVE for b in molecule.GetBonds())
    label(1840, 581, f"{molecule.GetNumBonds()} bonds · {datives} dative bonds")
    row.append(molecule_panel(partial, x=20, camera=camera))
    row.append(molecule_panel(atoms, x=780, camera=camera))
    row.append(molecule_panel(molecule, x=1540, camera=camera))
    return row


def main() -> None:
    reference = Chem.MolFromMolFile(
        str(ROOT / "tests/data/sdf/MoNNMo.sdf"), sanitize=False, removeHs=False
    )
    assert reference is not None
    total_charge = Chem.GetFormalCharge(reference)
    # Follow the fixture's two unpaired electrons as the triplet input constraint.
    spin_multiplicity = sum(atom.GetNumRadicalElectrons() for atom in reference.GetAtoms()) + 1
    assert total_charge == 0 and spin_multiplicity == 3
    # Only XYZ coordinates and electronic constraints go into reconstruction.
    xyz = Chem.MolToXYZBlock(reference)
    atoms = Chem.MolFromXYZBlock(xyz)
    assert atoms is not None
    for atom in atoms.GetAtoms():
        atom.SetNoImplicit(True)
    atoms.UpdatePropertyCache(strict=False)

    config = MolGRConfig()
    config.cpp_backend.max_threads = 1
    molecule = xyz_to_rdmol(
        xyz, total_charge=total_charge, spin_multiplicity=spin_multiplicity, config=config
    )
    assert molecule.GetNumAtoms() == atoms.GetNumAtoms() == 176
    assert atoms.GetNumBonds() == 0
    assert molecule.GetNumBonds() == 191
    assert Chem.GetFormalCharge(molecule) == 0
    assert sum(b.GetBondType() == Chem.BondType.DATIVE for b in molecule.GetBonds()) == 10
    assert np.allclose(atoms.GetConformer().GetPositions(), molecule.GetConformer().GetPositions())

    metals = [atom for atom in molecule.GetAtoms() if atom.GetSymbol() == "Mo"]
    assert len(metals) == 2
    assert all(atom.GetFormalCharge() == 3 for atom in metals)
    assert all(atom.GetIntProp("MOLGR_METAL_UNPAIRED_ELECTRONS") == 1 for atom in metals)
    assert all(
        atom.GetNumRadicalElectrons() == 0
        for atom in molecule.GetAtoms()
        if atom.GetSymbol() != "Mo"
    )
    equivalent, details = check_equivalence(
        reference, molecule, use_chirality=False, ignore_metal_coordination_bonds=False
    )
    assert equivalent, details.reason

    # Validate the selected example against its coordinate-corrected reference.
    example_xyz = (ROOT / "tests/data/xyz/338-S.xyz").read_text(encoding="utf-8")
    example_atoms = Chem.MolFromXYZBlock(example_xyz)
    assert example_atoms is not None
    for atom in example_atoms.GetAtoms():
        atom.SetNoImplicit(True)
    example_atoms.UpdatePropertyCache(strict=False)
    example_fixture = next(
        iter(
            Chem.SDMolSupplier(
                str(ROOT / "tests/data/sdf/338-S.sdf"), removeHs=False, sanitize=False
            )
        )
    )
    assert example_fixture is not None
    example_reference = Chem.AddHs(Chem.MolFromSmiles(example_fixture.GetProp("SOURCE_SMILES")))
    example_molecule = None
    for backend in ("cpp", "python"):
        result = xyz_to_rdmol(
            example_xyz, total_charge=0, spin_multiplicity=1, backend=backend, config=config
        )
        assert result.GetNumAtoms() == example_atoms.GetNumAtoms() == 67
        assert example_atoms.GetNumBonds() == 0
        assert result.GetNumBonds() == 89
        assert Chem.GetFormalCharge(result) == 0
        assert sum(b.GetBondType() == Chem.BondType.DATIVE for b in result.GetBonds()) == 24
        metals = [a for a in result.GetAtoms() if a.GetSymbol() in ("Fe", "Pd")]
        assert [(a.GetSymbol(), a.GetFormalCharge()) for a in metals] == [
            ("Fe", 2),
            ("Pd", 2),
            ("Fe", 2),
        ]
        assert all(a.GetIntProp("MOLGR_METAL_UNPAIRED_ELECTRONS") == 0 for a in metals)
        assert all(a.GetNumRadicalElectrons() == 0 for a in result.GetAtoms())
        assert np.allclose(
            example_atoms.GetConformer().GetPositions(),
            result.GetConformer().GetPositions(),
            atol=1e-5,
            rtol=0,
        )
        equivalent, details = check_equivalence(
            example_reference, result, use_chirality=True, ignore_metal_coordination_bonds=False
        )
        assert equivalent, details.reason
        if backend == "cpp":
            example_molecule = result
    assert example_molecule is not None

    # The principal axes expose the asymmetric ligands in a common camera view.
    positions = example_atoms.GetConformer().GetPositions()
    _, _, axes = np.linalg.svd(positions - positions.mean(axis=0), full_matrices=False)
    example_camera = axes.T
    if np.linalg.det(example_camera) < 0:
        example_camera[:, 2] *= -1
    mo_partial, mo_error = failed_rdkit_reconstruction(xyz, total_charge)
    example_partial, example_error = failed_rdkit_reconstruction(example_xyz, 0)
    print(f"RDKit {rdBase.rdkitVersion}: MoNNMo: {mo_error}; 338-S: {example_error}")
    root = ET.fromstring("""<svg xmlns="http://www.w3.org/2000/svg"
        width="2160" height="1140" viewBox="0 0 2160 1140" role="img"
        aria-labelledby="hero-title hero-description">
      <title id="hero-title">RDKit DetermineBonds and MolGR on two metal complexes</title>
      <desc id="hero-description"/>
      <rect width="2160" height="1140" rx="18" fill="#ffffff"/>
      <g font-family="DejaVu Sans, sans-serif" text-anchor="middle" fill="#243741">
        <text x="320" y="42" font-size="23" font-weight="600">RDKit DetermineBonds</text>
        <text x="1080" y="42" font-size="23" font-weight="600">XYZ coordinates</text>
        <text x="1840" y="42" font-size="23" font-weight="600">MolGR</text>
        <text x="320" y="67" font-size="14" fill="#73818a" id="rdkit-version"/>
        <text x="1080" y="67" font-size="14" fill="#73818a">Atoms without connectivity</text>
        <text x="1840" y="67" font-size="14" fill="#73818a">Bonds, orders and formal charges</text>
      </g>
      <path d="M60 600H2100" stroke="#e6ebed" stroke-width="1"/>
    </svg>""")
    version_label = root.find(".//*[@id='rdkit-version']")
    assert version_label is not None
    version_label.text = f"RDKit {rdBase.rdkitVersion} · partial graphs after failure"
    description = root.find(f"{{{SVG_NS}}}desc")
    assert description is not None
    description.text = (
        "Two examples, three columns, all rendered with rdkit-dof and a shared camera per row. "
        "Middle: the original XYZ atoms with implicit hydrogens disabled. Both algorithms "
        "independently receive this XYZ and total charge. DetermineBonds accepts a charge "
        "constraint but has no spin-multiplicity input; MolGR accepts both constraints. "
        f"Left: actual intermediate graphs after RDKit {rdBase.rdkitVersion} DetermineBonds "
        f"failed with {mo_error} on MoNNMo and {example_error} on 338-S. "
        f"These contain {mo_partial.GetNumBonds()} and {example_partial.GetNumBonds()} single "
        "bonds respectively and are not successful reconstructions. "
        "Right: actual MolGR C++ results. Top: MoNNMo, 176 atoms, charge 0, multiplicity 3, "
        "191 bonds, 10 dative bonds, two Mo(III) centers with one unpaired electron each. "
        "Bottom: 338-S, 67 atoms, charge 0, multiplicity 1, 89 bonds, 24 dative bonds, "
        "two Fe(II) centers and one Pd(II) center. Both MolGR graphs match their references "
        "including coordination and resonance; 338-S also matches corrected stereochemistry. "
        "These specific examples and default RDKit settings are not a general benchmark."
    )
    root.append(
        comparison_row(atoms, molecule, mo_partial, name="MoNNMo", charge=0, multiplicity=3)
    )
    root.append(
        comparison_row(
            example_atoms,
            example_molecule,
            example_partial,
            name="338-S",
            charge=0,
            multiplicity=1,
            offset=540,
            camera=example_camera,
        )
    )
    destination = ROOT / "docs/assets/molgr-reconstruction.svg"
    destination.parent.mkdir(parents=True, exist_ok=True)
    ET.ElementTree(root).write(destination, encoding="utf-8", xml_declaration=True)
    print(destination)


if __name__ == "__main__":
    main()
