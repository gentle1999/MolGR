# Start

[Tutorials](../README.md#tutorials) · [简体中文](first-reconstruction.zh-CN.md)

Reconstruct the Fe–Pd–Fe complex 338-S from XYZ coordinates with Python and draw its coordination bonds with rdkit-dof.

## 1. Prepare the input

Download [338-S.xyz](../../tests/data/xyz/338-S.xyz). Open a terminal in the same directory and install the dependencies.

```bash
pip install molgr rdkit-dof
```

If your platform requires a source build, follow the [build guide](../development/DEVELOPMENT.md).

## 2. Run the reconstruction

Save `reconstruct.py` alongside the XYZ file. Coordinates are in Å. The comment gives charge 0 and spin multiplicity 1.

```python
from pathlib import Path

from rdkit import Chem
from rdkit_dof import MolToDofImage
from molgr.interface import xyz_to_rdmol

xyz = Path("338-S.xyz").read_text(encoding="utf-8")
mol = xyz_to_rdmol(xyz, total_charge=0, spin_multiplicity=1)
dative = sum(b.GetBondType() == Chem.BondType.DATIVE for b in mol.GetBonds())
print(mol.GetNumAtoms(), mol.GetNumBonds(), dative, Chem.GetFormalCharge(mol))
for atom in mol.GetAtoms():
    if atom.GetSymbol() in {"Fe", "Pd"}:
        print(atom.GetSymbol(), atom.GetFormalCharge(), atom.GetDegree())

svg = MolToDofImage(mol, size=(720, 480), return_image=False)
Path("338-S.svg").write_text(svg, encoding="utf-8")
```

```bash
python reconstruct.py
```

The first line gives the atom count, bond count, coordination bond count and total charge. Each subsequent line gives a metal, its formal charge and its neighbour count.

```text
67 89 24 0
Fe 2 10
Pd 2 4
Fe 2 10
```

## 3. View the coordination bonds

Open `338-S.svg` in a browser. The rendering uses the original coordinates and shows explicit hydrogens.

![rdkit-dof rendering of the reconstructed 338-S complex with two Fe centers and one Pd center.](../assets/338-S.svg)

Pd has four coordination bonds. Each Fe binds ten carbons across two five-membered rings, bringing the total to 24.

[Batch processing](../usage/batches.md) · [API parameters](../reference/api.md) · [Reconstruction model](../explanation/reconstruction-model.md)
