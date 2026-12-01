# 入门

[Tutorials · 教程](../README.zh-CN.md#tutorials--教程) · [English](first-reconstruction.md)

用 Python 从 XYZ 坐标重建 Fe–Pd–Fe 配合物 338-S，并用 rdkit-dof 绘制配位键。

## 1. 准备输入

将 [338-S.xyz](../../tests/data/xyz/338-S.xyz) 下载到工作目录，在该目录打开终端，安装 MolGR 和 rdkit-dof。

```bash
pip install molgr rdkit-dof
```

若当前平台需要从源码构建 MolGR，请参阅[构建指南](../development/DEVELOPMENT.zh-CN.md)。

## 2. 运行重建

将下面的代码保存为同一目录下的 `reconstruct.py`。XYZ 注释给出总电荷 0、自旋多重度 1，坐标单位为 Å。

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

在终端运行脚本。

```bash
python reconstruct.py
```

预期输出

```text
67 89 24 0
Fe 2 10
Pd 2 4
Fe 2 10
```

## 3. 查看配位键

用浏览器打开脚本生成的 `338-S.svg`。rdkit-dof 直接使用重建分子中的三维坐标绘图，并保留显式氢。

![rdkit-dof 渲染的 338-S 重建结果，含两个 Fe 中心和一个 Pd 中心。](../assets/338-S.svg)

图中 Pd 与四个配位原子相连，每个 Fe 与两个五元环上的十个碳原子相连，合计正好是上一步统计的 24 条配位键。

下一步按任务查阅[批量处理](../usage/batches.zh-CN.md)，或查阅 [API 参数](../reference/api.zh-CN.md)。电荷、多重度和化学表示之间的关系见[重建模型](../explanation/reconstruction-model.zh-CN.md)。
