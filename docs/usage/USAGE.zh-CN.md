# 重建操作指南

[文档目录](../README.zh-CN.md) · [English](USAGE.md)

在已安装 MolGR 的仓库根目录运行文件示例。第一次使用时，先完成 [338-S 教程](../tutorials/first-reconstruction.zh-CN.md)。

- [批量处理与多进程并行](batches.zh-CN.md)
- [查看诊断并重试失败输入](diagnostics.zh-CN.md)

## 选择后端与后处理

下面用 Python 参考后端重建测试结构 `ABACAL`，关闭配位键补全和立体化学标注。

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

不传 `config` 时会使用可修改的全局对象 `molgr.config.CONFIG`；显式传入独立实例可让设置仅作用于该次调用。更多内容见[配置字段](../../src/molgr/config.py)及[批量与多进程设置](batches.zh-CN.md#多进程并行)。

## SMILES 与显式氢

重建的直接返回值是带输入三维坐标和全部显式氢的 RDKit 分子。SMILES、SDF 等文件或字符串是由该对象进一步导出的表示，各自能够保存的信息取决于格式与写出选项。

需要在返回前验证 SMILES 导出时，设置 `config.interface.require_smiles_roundtrip = True`。使用 `molgr.mol_from_smiles()` 读回局域键级和全部显式氢节点。需要 RDKit 芳香键表示时，在重建和读取两端均传入 `kekulize=False`。普通 SMILES 不保存三维坐标，也不完整保存 MolGR 的电子态信息；需要几何时请保留原始 Mol 或导出合适的结构文件。

完整约定、`SMILES_ROUNDTRIP_FAILED` 诊断和可选立体化学校验见 [SMILES 往返说明](../smiles-roundtrip.zh-CN.md)。
