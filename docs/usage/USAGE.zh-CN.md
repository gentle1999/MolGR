# 重建操作指南

[文档目录](../README.zh-CN.md) · [English](USAGE.md)

安装 MolGR 后，在仓库根目录运行文件示例。初次使用可先看 [338-S 教程](../tutorials/first-reconstruction.zh-CN.md)。

- [批量处理与多进程并行](batches.zh-CN.md)
- [查看诊断并重试失败输入](diagnostics.zh-CN.md)

## 选择后端与后处理

用 Python 参考后端重建 `ABACAL`，关闭配位键补全和立体化学标注。

```python
from pathlib import Path
from molgr.interface import xyz_to_rdmol

xyz = Path("tests/data/tmqmg/reconstruction/ABACAL.xyz").read_text()
mol = xyz_to_rdmol(
    xyz, total_charge=0, spin_multiplicity=1, backend="python",
    make_dative_bonds=False, make_stereochemistry=False,
)
```

两种后端均使用已安装的原生扩展。配位键和立体化学选项独立于电荷、自旋目标及可选的 SMILES 往返校验。

## 比较一个结构的电子分配

以电中性的双重态 CuCl₂ 为例，查看前两个候选中铜原子的形式电荷和未配对电子数。

```python
from molgr import xyz_to_rdmol_candidates

xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
rows = xyz_to_rdmol_candidates(xyz, total_charge=0, spin_multiplicity=2,
                               top_k=2, return_score_details=True)
for mol, details in rows:
    cu = details.trace.metal_states[0]
    print(details.rank, cu.formal_charge, cu.unpaired_electrons)
```

输出 `1 2 1` 和 `2 1 0`，依次为名次、Cu 形式电荷和 Cu 未配对电子数。默认每项是带坐标的 RDKit 分子。设置 `return_score_details=True` 可同时获取评分。

`top_k` 限制每帧返回的不同图数。省略时返回搜索范围内所有通过后处理的不同图。生成器只能遍历一次。用 `next(rows, None)` 取下一张，`list(rows)` 保存剩余图，`rows.close()` 提前结束。

## 为单次调用配置参数

```python
from pathlib import Path
from molgr.config import MolGRConfig
from molgr.interface import xyz_to_rdmol

config = MolGRConfig()
config.cpp_backend.max_threads = 1
config.cpp_backend.enable_target_bucket_parallelism = False
config.cpp_backend.enable_candidate_scoring_parallelism = False

mol = xyz_to_rdmol(
    Path("tests/data/xyz/338-S.xyz").read_text(encoding="utf-8"),
    total_charge=0,
    spin_multiplicity=1,
    config=config,
)
```

默认使用可修改的全局对象 `molgr.config.CONFIG`。传入独立的 `config` 可将设置限定于本次调用。[配置字段](../../src/molgr/config.py) · [批量与并行](batches.zh-CN.md#多进程并行)

## SMILES 与显式氢

保留原始 RDKit 分子可保存坐标、显式氢和电子标注。普通 SMILES 会丢失坐标和部分电子标注。

设置 `config.interface.require_smiles_roundtrip = True` 可在返回前[校验 SMILES](../smiles-roundtrip.zh-CN.md)。用 `molgr.mol_from_smiles()` 读回显式氢和局域键级。如需 RDKit 芳香键，重建和读取时均传入 `kekulize=False`。
