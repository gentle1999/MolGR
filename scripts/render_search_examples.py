"""Render the molecular examples for both search-rules pages with rdkit-dof.

Run in the benchmark environment: python -m scripts.render_search_examples
"""

import xml.etree.ElementTree as ET
from math import cos, radians, sin
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit_dof import DofDrawSettings, MolToDofImage

from molgr.interface import xyz_to_rdmol
from molgr.utils.post_process import make_dative_bond


ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "docs/assets/search-rules"
CASES = ROOT / "tests/data/tmqmg/backend_parity"
SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
INK = "#243741"
TEAL = "#17665f"


def element(parent, tag, **attrs):
    return ET.SubElement(parent, f"{{{SVG}}}{tag}", {k: str(v) for k, v in attrs.items()})


def localized_text(node, value):
    if isinstance(value, tuple):
        node.text, node.attrib["data-en"] = value
    else:
        node.text = value


def label(parent, x, y, value, size=17, color=INK):
    localized_text(element(parent, "text", x=x, y=y, fill=color, **{"font-size": size}), value)


def sheet(title):
    root = ET.Element(
        f"{{{SVG}}}svg",
        {
            "width": "600",
            "height": "214",
            "viewBox": "0 0 600 214",
            "font-family": "WenQuanYi Micro Hei, Microsoft YaHei, PingFang SC, sans-serif",
            "text-anchor": "middle",
            "role": "img",
        },
    )
    localized_text(element(root, "title"), title)
    element(root, "rect", width=600, height=214, fill="white")
    element(root, "path", d="M300 16V198", stroke="#d3dedb")
    return root


def panel(root, mol, side, heading, caption, *, camera=None, size=(294, 147)):
    display = Chem.Mol(mol)
    display.UpdatePropertyCache(strict=False)
    if camera is not None:
        conf = display.GetConformer()
        coords = conf.GetPositions() @ camera
        for i, xyz in enumerate(coords):
            conf.SetAtomPosition(i, xyz)
    # Draw a copy with the input's explicit atoms and 3D conformer.
    drawing = MolToDofImage(
        display,
        size=size,
        return_image=False,
        settings=DofDrawSettings(env_file=None, min_alpha=0.80),
        clearBackground=False,
        padding=0.08,
        prepareMolsBeforeDrawing=False,
    )
    x = 300 * side
    element(root, "g", transform=f"translate({x + (300 - size[0]) / 2} 32)").extend(
        ET.fromstring(drawing)
    )
    label(root, x + 150, 23, heading)
    label(root, x + 150, 200, caption, 16, TEAL)


def write(root, name):
    ET.indent(root)
    translations = [
        (node, node.attrib.pop("data-en")) for node in root.iter() if "data-en" in node.attrib
    ]
    tree = ET.ElementTree(root)
    tree.write(FIGURES / f"{name}.zh-CN.svg", encoding="utf-8", xml_declaration=True)
    for node, english in translations:
        node.text = english
    tree.write(FIGURES / f"{name}.en.svg", encoding="utf-8", xml_declaration=True)


def fixture(name):
    xyz = (CASES / f"{name}.xyz").read_text()
    mol = xyz_to_rdmol(xyz, 0, 1)
    source = Chem.MolFromXYZBlock(xyz)
    assert [a.GetSymbol() for a in mol.GetAtoms()] == [a.GetSymbol() for a in source.GetAtoms()]
    assert np.allclose(mol.GetConformer().GetPositions(), source.GetConformer().GetPositions())
    return mol


def formate():
    root = sheet(
        (
            "甲酸根两条等长 C–O 键在钠位置改变前后的分配",
            "Formate bond orders as sodium changes position",
        )
    )
    for side, sign in enumerate((1, -1)):
        xyz = f"5\n\nNa -1.68 {2.92 * sign} 0\nC 0 0 0\nO -.625 1.082532 0\nO -.625 -1.082532 0\nH 1.1 0 0\n"
        mol = xyz_to_rdmol(xyz, 0, 1, make_dative_bonds=False)
        near, far = (2, 3) if sign == 1 else (3, 2)
        assert mol.GetAtomWithIdx(near).GetFormalCharge() == -1
        assert [mol.GetBondBetweenAtoms(1, i).GetBondTypeAsDouble() for i in (near, far)] == [1, 2]
        position = "上" if sign == 1 else "下"
        side_name = "upper" if sign == 1 else "lower"
        panel(
            root,
            mol,
            side,
            (f"Na 靠近{position}方的氧", f"Na near {side_name} oxygen"),
            (f"{position}方为 C–O⁻", f"C–O⁻ on the {side_name} side"),
        )
    write(root, "formate")


def phosphoranide():
    mol = fixture("BUBNUK")
    p = next(a for a in mol.GetAtoms() if a.GetSymbol() == "P" and a.GetFormalCharge() == -1)
    donors = [a for a in p.GetNeighbors() if a.GetSymbol() in ("N", "O")]
    assert sorted(a.GetSymbol() for a in donors) == ["N", "N", "O", "O"]
    # Display only the first shell in the inset, using its original atom positions.
    positions = mol.GetConformer().GetPositions()
    local = Chem.RWMol()
    center = local.AddAtom(Chem.Atom(p))
    conf = Chem.Conformer(5)
    conf.SetAtomPosition(center, positions[p.GetIdx()])
    for atom in donors:
        idx = local.AddAtom(Chem.Atom(atom))
        conf.SetAtomPosition(idx, positions[atom.GetIdx()])
        local.AddBond(center, idx, mol.GetBondBetweenAtoms(p.GetIdx(), atom.GetIdx()).GetBondType())
    local.AddConformer(conf)
    local.UpdatePropertyCache(strict=False)
    vectors = [positions[a.GetIdx()] - positions[p.GetIdx()] for a in donors]
    oxygens = [v for a, v in zip(donors, vectors) if a.GetSymbol() == "O"]
    axis = oxygens[0] - oxygens[1]
    axis /= np.linalg.norm(axis)
    nitrogens = [v for a, v in zip(donors, vectors) if a.GetSymbol() == "N"]
    # View the two equatorial N atoms from their bisector, with an oblique axial view.
    up = -(nitrogens[0] + nitrogens[1])
    up -= axis * np.dot(axis, up)
    up /= np.linalg.norm(up)
    across = (axis + np.cross(axis, up)) / np.sqrt(2)
    camera = np.column_stack((across, up, np.cross(across, up)))
    angle = np.degrees(np.arccos(np.dot(*oxygens) / np.prod([np.linalg.norm(v) for v in oxygens])))
    assert angle > 165
    root = sheet(("BUBNUK 的完整输出和 P⁻ 邻近的四个原子", "BUBNUK and the four atoms around P⁻"))
    panel(
        root,
        mol,
        0,
        ("BUBNUK · 完整分子", "BUBNUK · full structure"),
        ("MolGR 重建结果", "MolGR reconstruction"),
        camera=camera,
    )
    panel(
        root,
        local,
        1,
        ("P⁻ 周围的四根配体键", "Four bonds around P⁻"),
        (f"轴向 O–P–O 夹角 {angle:.0f}°", f"Axial O–P–O angle {angle:.0f}°"),
        camera=camera,
    )
    write(root, "phosphoranide")


def peroxide():
    mol = fixture("YEVWAX")
    positions = mol.GetConformer().GetPositions()
    root = sheet(
        (
            "YEVWAX 的重建结果和两条过氧键的坐标距离",
            "Reconstructed YEVWAX and its two peroxide bond lengths",
        )
    )
    # A view oblique to the ligand plane separates both O–O groups.
    normal = np.array([3, -3, 5]) / np.sqrt(43)
    horizontal = np.array([1, 1, 0]) / np.sqrt(2)
    camera = np.column_stack((horizontal, np.cross(normal, horizontal), normal))
    assert mol.GetAtomWithIdx(0).GetFormalCharge() == 6
    panel(
        root,
        mol,
        0,
        ("YEVWAX · 完整分子", "YEVWAX · full structure"),
        ("Mo 的形式电荷为 +6", "Mo formal charge +6"),
        camera=camera,
    )
    label(root, 450, 23, ("两组配位的氧", "Two coordinated O₂ groups"))
    for y, (first, second) in zip((81, 145), ((1, 2), (15, 16))):
        length = np.linalg.norm(positions[first] - positions[second])
        assert 1.4 <= length <= 1.65
        assert mol.GetBondBetweenAtoms(first, second).GetBondTypeAsDouble() == 1
        assert all(mol.GetAtomWithIdx(i).GetFormalCharge() == -1 for i in (first, second))
        label(root, 395, y, "O⁻—O⁻", 23)
        label(root, 507, y, f"{length:.3f} Å")
    label(root, 450, 200, ("每组净电荷 −2", "Net charge −2 per group"), 16, TEAL)
    write(root, "peroxide")


def geometry():
    root = sheet(
        (
            "同样的两条 N=O 键在 125° 和 180° 时的终态检查",
            "Final-state check for nitronium at 125° and 180°",
        )
    )
    for side, angle in enumerate((125, 180)):
        mol = Chem.MolFromSmiles("O=[N+]=O")
        conf = Chem.Conformer(3)
        conf.SetAtomPosition(0, (1.23, 0, 0))
        conf.SetAtomPosition(1, (0, 0, 0))
        conf.SetAtomPosition(2, (1.23 * cos(radians(angle)), 1.23 * sin(radians(angle)), 0))
        mol.AddConformer(conf)
        panel(
            root,
            mol,
            side,
            f"O–N–O   {angle}°",
            ("排除该终态", "Final state rejected")
            if side == 0
            else ("通过此项检查", "Passes this check"),
        )
    write(root, "nitronium")


def coordination():
    ligand = Chem.AddHs(Chem.MolFromSmiles("C#N"))
    mol = Chem.CombineMols(ligand, Chem.MolFromSmiles("[Fe+2].[Zn+2]"))
    conf = Chem.Conformer(5)
    for i, xyz in enumerate(((-1.16, 0, 0), (0, 0, 0), (-2.22, 0, 0), (1.2, 0, 1.65), (2.4, 0, 0))):
        conf.SetAtomPosition(i, xyz)
    mol.AddConformer(conf)
    result = make_dative_bond(mol)
    assert result.GetBondBetweenAtoms(1, 4).GetBondType() == Chem.BondType.DATIVE
    assert result.GetBondBetweenAtoms(1, 3) is None
    camera = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    root = sheet(
        (
            "两个金属均可见时，腈氮沿键轴向 Zn 配位",
            "Nitrile nitrogen coordinates to axial Zn when both metals are visible",
        )
    )
    panel(
        root,
        mol,
        0,
        ("补配位键前", "Before bond completion"),
        ("Fe 距 N 2.04 Å", "Fe is 2.04 Å from N"),
        camera=camera,
    )
    panel(
        root,
        result,
        1,
        ("补配位键后", "After bond completion"),
        ("沿键轴指向 Zn · 2.40 Å", "Axial Zn · 2.40 Å"),
        camera=camera,
    )
    write(root, "nitrile")


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True, parents=True)
    formate()
    phosphoranide()
    peroxide()
    geometry()
    coordination()
