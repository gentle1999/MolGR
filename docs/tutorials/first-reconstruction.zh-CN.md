# 入门

[Tutorials · 教程](../README.zh-CN.md#tutorials--教程) · [English](first-reconstruction.md)

用 Python 从 XYZ 坐标重建 Fe–Pd–Fe 配合物 338-S，并用 rdkit-dof 绘制配位键。

## 1. 准备输入

下载 [338-S.xyz](../../tests/data/xyz/338-S.xyz)，在文件所在目录打开终端并安装依赖。

```bash
pip install molgr rdkit-dof
```

若当前平台需要从源码构建 MolGR，请参阅[构建指南](../development/DEVELOPMENT.zh-CN.md)。

## 2. 运行重建

在同一目录保存 `reconstruct.py`。XYZ 坐标单位为 Å，注释给出总电荷 0、自旋多重度 1。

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

首行依次为原子数、总键数、配位键数和总电荷。其余各行列出金属元素、形式电荷和相邻原子数。

```text
67 89 24 0
Fe 2 10
Pd 2 4
Fe 2 10
```

## 3. 查看配位键

用浏览器打开 `338-S.svg`。图中保留原始三维坐标和显式氢。

![rdkit-dof 渲染的 338-S 重建结果，含两个 Fe 中心和一个 Pd 中心。](../assets/338-S.svg)

Pd 有 4 条配位键，每个 Fe 与两个五元环的 10 个碳相连，共 24 条配位键。

[批量处理](../usage/batches.zh-CN.md) · [API 参数](../reference/api.zh-CN.md) · [重建模型](../explanation/reconstruction-model.zh-CN.md)
