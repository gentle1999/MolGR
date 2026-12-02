# 排查重建失败

[文档目录](../README.zh-CN.md) · [English](diagnostics.md)

输入无效、找不到满足目标的重建结果，或后端与后处理失败时，单分子接口会抛出 `ReconstructionError`。可直接读取结构化诊断：

```python
from molgr import ReconstructionError
from molgr.interface import xyz_to_rdmol

try:
    # 单电子体系不可能具有单重态多重度。
    xyz_to_rdmol("1\nhydrogen\nH 0 0 0\n", spin_multiplicity=1)
except ReconstructionError as exc:
    print(exc.diagnostics.code.value)
    print(exc.diagnostics.stage)
```

```text
INVALID_ELECTRONIC_TARGET
input.electronic_state
```

上例的中性氢原子只有一个电子。如果输入确实是中性氢原子，使用 `spin_multiplicity=2` 重新调用。处理批量失败项时，先检查该项的 `status`，重试时使用对应请求。

需要检查失败样例时，可设置 `config.interface.reconstruction_failure_policy = "return_suspicious"`，在重建失败后返回 Open Babel 的初始键感知结果。此分子是**待审核结果**，携带 `_MolGRReconstructionStatus="suspicious_fallback"`；输入校验仍可能抛出异常。批量处理中，此类分子的 `status` 仍非 `None`。[诊断代码与字段](../../src/molgr/diagnostics.py)

[诊断代码与失败策略](../reference/api.zh-CN.md#诊断与失败策略)
