# 排查重建失败

[文档目录](../README.zh-CN.md) · [English](diagnostics.md)

单分子接口在输入校验、搜索、后端执行或后处理失败时抛出 `ReconstructionError`。从 `exc.diagnostics` 读取原因。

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

中性氢原子只有一个电子，重试时设 `spin_multiplicity=2`。批量重试前检查失败项的 `status` 和原请求。

设置 `config.interface.reconstruction_failure_policy = "return_suspicious"` 后，重建失败时可能返回 Open Babel 初始图。带 `_MolGRReconstructionStatus="suspicious_fallback"` 的图需人工复核，批处理的 `status` 仍非 `None`。输入校验失败仍会抛出异常。[诊断字段](../../src/molgr/diagnostics.py)

[诊断代码与失败策略](../reference/api.zh-CN.md#诊断与失败策略)
