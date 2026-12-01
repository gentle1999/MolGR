# MolGR

MolGR 根据 XYZ 坐标、总电荷和自旋多重度重建分子图，返回保留三维坐标的 RDKit 分子。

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

[English](README.md) · [文档](docs/README.zh-CN.md) · [快速开始](#快速开始) · [示例](docs/tutorials/first-reconstruction.zh-CN.md) · [基准测试](#基准测试) · [引用](#引用)

## 概述

XYZ 文件记录了原子的位置，却没有给出键级、形式电荷或未配对电子的分布。MolGR（Molecular Graph Reconstructor）从 Open Babel 感知的初始成键关系出发，搜索符合总电荷和多重度约束的分子图。对于金属配合物，每种候选金属态都决定了配体需要承担的电荷和未配对电子数。输出保留输入坐标，默认推断配位键并标注立体化学。

![两种金属配合物的 RDKit 重建失败中间图（左）、输入坐标（中）与 MolGR 重建结果（右）。](docs/assets/molgr-reconstruction.svg)

图中两例分别为双核钼配合物和 Fe–Pd–Fe 配合物。[示例坐标、参考结构与绘图方法](docs/assets/README.zh-CN.md)

## 安装

```bash
pip install molgr
```

## 快速开始

重建中性单重态钌配合物 JEGLOA。它含有一个通过硒原子与钌配位的二甲硒醚配体（CH₃–Se–CH₃）。从下方完整的 XYZ 坐标（Å）出发，检查钌的形式电荷和配体的两条 Se–C 键。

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

![JEGLOA 参考图与七种方法的输出。RDKit 展示报错时保留的中间图，cell2mol 未返回分子。](docs/assets/jegloa-grid.svg)

竖线左侧为参考图。所有分子图都保留了输入坐标中的六个氢原子。xyz2mol_tm 一栏使用转为 SMILES 前的三维结构，已核对其成键和电荷与最终输出一致。在这个结构上，MolGR 的两个后端均匹配发布的参考图。五种对照方法中，xyz2mol_tm（Hückel）把一个甲基拆成了独立片段，Open Babel 和 xyzgraph 返回的图与参考图不等价，RDKit DetermineBonds 在分配键级时报错，cell2mol v2 未返回分子。[评测设置](benchmarks/dataset_xyz_benchmark/README.zh-CN.md)

坐标取自 Kneiding 等人的 tmQMg 数据集，参考结构采用 tmQMg-Corrected v2026-11-23 发布的 JEGLOA Lewis 图。[JEGLOA 参考结构与成键证据](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/README.md) · [数据署名与许可](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md)

## 基准测试

[![七种方法在五套数据上的重建与评分结果、参考图匹配率和重建耗时分布。](docs/assets/benchmark.svg)](docs/assets/benchmark.svg)

图中 MolGR C++ 和 Python 两组结果对应同一源码提交 [`b6b93d6`](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4)。

每种方法均在同一组 560,384 个合格结构上评测。堆叠条展示重建与图比较的各类结果。重建耗时中位数包含失败样本，重建超时按 10 秒计。参考图比较另设 5 秒时限，允许共振等价，忽略立体标记和金属配位键。[解读评测结果并下载汇总数据](docs/benchmarks/results.zh-CN.md)

## 文档

- [入门](docs/tutorials/first-reconstruction.zh-CN.md) — 用 rdkit-dof 直接查看 Fe–Pd–Fe 配合物的配位环境。
- [操作指南](docs/usage/USAGE.zh-CN.md) — 批量处理分子、选择后端和诊断重建失败。
- [API 参考](docs/reference/api.zh-CN.md) — 查阅输入、返回值、配置默认值和诊断字段。
- [重建模型与适用范围](docs/explanation/reconstruction-model.zh-CN.md) — 了解电荷与自旋约束，以及分子图表示的适用边界。

## 引用

我们正在准备即将提交到 ChemRxiv 的 MolGR 预印本。

引用软件时，请注明 **Miao-jiong Tang 与 Ying-zi Luo，*MolGR (Molecular Graph Reconstructor)***，并附上实际使用的发布标签或提交号。引用评测结果时，请同时引用评测协议列出的数据集版本，并注明重建与图比较各自的时限。[MolGR 发布版本](https://github.com/gentle1999/MolGR/releases) · [评测协议](benchmarks/dataset_xyz_benchmark/protocol.zh-CN.md)
