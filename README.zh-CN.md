# MolGR

MolGR（Molecular Graph Reconstructor）是一种化学感知工具，在指定的总电荷和自旋多重度约束下，从原子的三维坐标重建分子图。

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

MolGR 根据原子间距离和元素的共价半径感知初始成键关系，并结合局部几何和官能团特征指派初始键级。在此基础上，MolGR 调整键级、形式电荷和未配对电子的分布，沿共轭体系搜索共振式，生成并筛选候选分子图。对于金属配合物，MolGR 将候选金属电子态与相应的配体结构配对评分。

返回的 RDKit `Mol` 保留输入中的全部原子（包括所有显式氢）及其原始三维坐标，并记录重建得到的键级、形式电荷和未配对电子数。默认情况下，MolGR 还会推断配位键并标注立体化学。

![两种金属配合物的 RDKit 重建失败中间图（左）、输入坐标（中）与 MolGR 重建结果（右）。](docs/assets/molgr-reconstruction.svg)

上行为双核钼配合物，下行为 Fe–Pd–Fe 配合物。对照中列的 XYZ 坐标与右列的 MolGR 结果，可以看到重建出的金属–配体配位键。左列展示 RDKit 在分配键级时报错后留下的中间结构。 [示例坐标、参考结构与绘图方法](docs/assets/README.zh-CN.md)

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

![左侧为 JEGLOA 参考结构，右侧为各方法的重建结果。](docs/assets/jegloa-grid.svg)

坐标取自 Kneiding 等人的 tmQMg 数据集，参考结构采用 tmQMg-Corrected 发布的 JEGLOA Lewis 图。[JEGLOA 参考结构与成键证据](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/README.md) · [数据署名与许可](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md) · [评测设置](benchmarks/dataset_xyz_benchmark/README.zh-CN.md)

## 基准测试

十种实现分别处理了七个数据集的 566,800 条输入，其中 566,540 条有经核验的参考图。按输入多重度对整库分组。只要库中含有非单重态，该库的单重态也随整库进入第二组。

### 仅含单重态的三个数据集

在 305,027 个可评分结构中，MolGR C++ 的 Top-1 匹配率为 99.212%，Top-10 为 99.709%。

[![GEOM-QM9、GEOM-Drugs 和 tmQMg-Corrected 的匹配率、重建结果与耗时](docs/assets/benchmark-singlets.svg)](docs/assets/benchmark-singlets.svg)

### 含非单重态的四个数据集

在 261,513 个可评分结构中，MolGR C++ 的 Top-1 匹配率为 99.520%，Top-10 为 99.577%。耗时统计覆盖全部 261,773 条输入。

[![BorylXAT-DB、BDE、Octa-MK 和 Duan 的匹配率、重建结果与耗时](docs/assets/benchmark-nonsinglets.svg)](docs/assets/benchmark-nonsinglets.svg)

前 *k* 个候选中只要有一张图与参考图匹配，该输入在 Top-*k* 就计为一次命中。短横线表示单图接口。每个数据集和组内汇总均标出最高 Top-1。Top-3、Top-5 和 Top-10 各列的最高值只有超过该 Top-1 才标出，并列者一并标记。因此 GEOM-QM9 仅标出 TMC-LewisGen 的 Top-1。

[完整评测结果与评分口径](docs/benchmarks/results.zh-CN.md) · [参评方法与原项目](benchmarks/README.zh-CN.md#可用方法)

## 文档

- [入门](docs/tutorials/first-reconstruction.zh-CN.md) — 用 rdkit-dof 直接查看 Fe–Pd–Fe 配合物的配位环境。
- [操作指南](docs/usage/USAGE.zh-CN.md) — 批量处理分子、选择后端和诊断重建失败。
- [API 参考](docs/reference/api.zh-CN.md) — 查阅输入、返回值、配置默认值和诊断字段。
- [重建模型与适用范围](docs/explanation/reconstruction-model.zh-CN.md) — 了解电荷与自旋约束，以及分子图表示的适用边界。

## 引用

我们正在准备即将提交到 ChemRxiv 的 MolGR 预印本。

引用软件时，请注明 **Miao-jiong Tang 与 Ying-zi Luo，*MolGR (Molecular Graph Reconstructor)***，并附上实际使用的发布标签或提交号。引用评测结果时，请同时引用评测协议列出的数据集版本，并注明重建与图比较各自的时限。[MolGR 发布版本](https://github.com/gentle1999/MolGR/releases) · [评测协议](benchmarks/dataset_xyz_benchmark/README.zh-CN.md)
