# MolGR

MolGR (Molecular Graph Reconstructor) is a chemical perception tool that reconstructs molecular graphs from 3D atomic coordinates under specified total charge and spin multiplicity constraints.

[![CI](https://github.com/gentle1999/MolGR/actions/workflows/ci.yaml/badge.svg)](https://github.com/gentle1999/MolGR/actions/workflows/ci.yaml)
[![PyPI](https://img.shields.io/pypi/v/molgr.svg)](https://pypi.org/project/molgr/)
[![PyPI downloads](https://img.shields.io/pypi/dm/molgr.svg)](https://pypi.org/project/molgr/)
[![Wheel](https://img.shields.io/pypi/wheel/molgr.svg)](https://pypi.org/project/molgr/)
![Platforms](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-4C8BF5)
![Python](https://img.shields.io/badge/python-3.8--3.14-3776AB?logo=python&logoColor=white)
![C++](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Development status](https://img.shields.io/badge/status-active%20development-F59E0B)
![Typing](https://img.shields.io/badge/typing-PEP%20561%20typed-2F74C0)
![Languages](https://img.shields.io/badge/languages-Python%20%7C%20C%2B%2B-00599C)
![Ruff](https://img.shields.io/badge/lint%20%26%20format-Ruff-D7FF64?logo=ruff&logoColor=261230)
[![License](https://img.shields.io/badge/license-GPL--2.0-blue.svg)](LICENSE)

[简体中文](README.zh-CN.md) · [Documentation](docs/README.md) · [Quickstart](#quickstart) · [Examples](docs/tutorials/first-reconstruction.md) · [Benchmarks](#benchmarks) · [Citation](#citation)

## Overview

MolGR infers initial connectivity from interatomic distances and covalent radii, then assigns initial bond orders using local geometry and functional group patterns. Starting from this graph, MolGR adjusts bond orders, formal charges, and unpaired electron assignments and explores resonance forms along conjugated systems to generate and screen candidate molecular graphs. For metal complexes, it scores each candidate metal electronic state together with its corresponding ligand structures.

The returned RDKit `Mol` retains every input atom, including all explicit hydrogens, at its original 3D coordinates. It records the reconstructed bond orders, formal charges, and unpaired electron counts. By default, MolGR also infers coordination bonds and assigns stereochemistry.

![RDKit intermediate graphs after failure (left), input coordinates (middle), and MolGR reconstructions (right) for two metal complexes.](docs/assets/molgr-reconstruction.svg)

The top row shows a dinuclear molybdenum complex and the bottom row an Fe–Pd–Fe complex. Compare the XYZ coordinates in the middle with the MolGR result on the right to see the inferred metal–ligand bonds. The left column shows the intermediate graphs RDKit retained when bond-order assignment failed. [Inputs, reference structures, and figure reproduction](docs/assets/README.md)

## Installation

```bash
pip install molgr
```

## Quickstart

Reconstruct JEGLOA, a neutral singlet ruthenium complex. The dimethyl selenide ligand (CH₃–Se–CH₃) binds to Ru through selenium. Starting from the full XYZ coordinates in ångströms, check the Ru formal charge and the two Se–C bonds.

```python
from molgr.interface import xyz_to_rdmol

xyz = """18
JEGLOA
Ru  0.6582  0.0880  0.0953
Se -1.8765 -0.3106  0.5345
Cl  0.0449  0.9180 -2.1073
Cl  0.7384 -2.2004 -0.7085
O   0.4757  2.9874  1.0039
O   1.3429 -1.0920  2.8174
O   3.5613  0.2857 -0.8340
C   0.5432  1.8818  0.6655
C   1.0785 -0.6381  1.7872
C   2.4742  0.2203 -0.4623
C  -2.4172 -1.2315 -1.1019
H  -3.5200 -1.3117 -1.0927
H  -1.9265 -2.2201 -1.0715
H  -2.0277 -0.6453 -1.9558
C  -2.6366  1.4348  0.0693
H  -2.1449  1.7684 -0.8658
H  -2.4206  2.1303  0.9008
H  -3.7289  1.3184 -0.0550
"""
mol = xyz_to_rdmol(xyz, total_charge=0, spin_multiplicity=1)
ru, se = mol.GetAtomWithIdx(0), mol.GetAtomWithIdx(1)
se_c_bonds = sum(atom.GetSymbol() == "C" for atom in se.GetNeighbors())
print("Ru formal charge:", ru.GetFormalCharge())
print("Se-C bonds:", se_c_bonds)
```

```text
Ru formal charge: 2
Se-C bonds: 2
```

![The JEGLOA reference structure is on the left and the reconstruction results for each method are on the right.](docs/assets/jegloa-grid.svg)

Coordinates are from tmQMg (Kneiding et al.). The reference is the JEGLOA Lewis graph in tmQMg-Corrected. [JEGLOA reference and structural evidence](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/README.md) · [Data credits and licenses](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md) · [Benchmark settings](benchmarks/dataset_xyz_benchmark/README.md)

## Benchmarks

Ten implementations processed 566,800 structures across seven datasets. Of these, 566,540 had verified reference graphs. Each dataset stays together, so a dataset with even one non-singlet appears in the second group with all its singlets.

### Three singlet-only datasets

MolGR C++ matched 99.212% of the 305,027 references at Top-1 and 99.709% at Top-10.

[![Match rates, outcomes and reconstruction times for GEOM-QM9, GEOM-Drugs and tmQMg-Corrected](docs/assets/benchmark-singlets.svg)](docs/assets/benchmark-singlets.svg)

### Four datasets containing non-singlets

MolGR C++ matched 99.520% of the 261,513 verified references at Top-1 and 99.577% at Top-10. Timings include all 261,773 inputs.

[![Match rates, outcomes and reconstruction times for BorylXAT-DB, BDE, Octa-MK and Duan](docs/assets/benchmark-nonsinglets.svg)](docs/assets/benchmark-nonsinglets.svg)

Top-*k* counts an input once if any of the first *k* candidates matches. A dash marks a single-graph interface. Each panel highlights the best Top-1 result. A higher-cutoff column earns a highlight only if its best result exceeds that Top-1 score. All ties at a highlighted value are marked. On GEOM-QM9, only TMC-LewisGen’s Top-1 qualifies.

[Benchmark results and scoring details](docs/benchmarks/results.md) · [Methods and upstream projects](benchmarks/README.md#available-methods)

## Documentation

- [Start](docs/tutorials/first-reconstruction.md) — render the Fe–Pd–Fe complex with rdkit-dof and inspect its coordination bonds.
- [Usage guide](docs/usage/USAGE.md) — process batches, choose a backend, and diagnose failed reconstructions.
- [API reference](docs/reference/api.md) — look up inputs, return values, configuration defaults, and diagnostics.
- [Reconstruction model](docs/explanation/reconstruction-model.md) — understand charge and spin constraints and the limits of the chemical representation.

## Citation

We are preparing a MolGR preprint for submission to ChemRxiv.

Cite the software as **Miao-jiong Tang and Ying-zi Luo, *MolGR (Molecular Graph Reconstructor)***, with the release tag or commit used in your work. For benchmark comparisons, also cite the dataset releases listed in the protocol and report the reconstruction and comparison time limits. [MolGR releases](https://github.com/gentle1999/MolGR/releases) · [Benchmark protocol](benchmarks/dataset_xyz_benchmark/README.md)
