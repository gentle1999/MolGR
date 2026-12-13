# SMILES 往返校验

设置 `config.interface.require_smiles_roundtrip = True`，用当前 RDKit 写出并读回重建图，按写出时的原子映射核对显式氢、键级和配位键方向。[English](smiles-roundtrip.md)

## 写出并读回

`validate_smiles_roundtrip(mol)` 返回通过校验的 SMILES，`mol_from_smiles(text)` 将其读为 RDKit 分子。

```python
from molgr import mol_from_smiles, validate_smiles_roundtrip

water = mol_from_smiles("[H]O[H]")
text = validate_smiles_roundtrip(water)
restored = mol_from_smiles(text)
print(restored.GetNumAtoms(), restored.GetNumBonds())  # 3 2
```

MolGR 重建图已含全部显式氢。其他分子须先将隐式氢（如 `O`）和原子上的氢计数（如 `[NH]`）展开为独立节点。

## 选择键与立体标记的表示

| 选项 | 默认值 | 使用方式 |
| --- | --- | --- |
| `kekulize` | `True` | 重建、校验和读回使用同一设置。`True` 保留局域整数键级，读回时跳过芳香性重新赋值；`False` 使用 RDKit 的芳香键表示与常规芳香性感知。两种模式都保留显式氢。 |
| `check_stereochemistry` | `False` | 仅用于 `validate_smiles_roundtrip`。设为 `True` 会额外核对映射后的四面体、双键及受支持的配位立体标记。 |
| `config.interface.require_smiles_roundtrip` | `False` | 控制重建返回前是否自动执行图校验。单独调用校验函数时始终执行检查。 |

`make_stereochemistry=True` 从坐标赋予立体标记。用 `validate_smiles_roundtrip(mol, check_stereochemistry=True)` 检查读回后是否保留这些标记。

## 哪些信息能保留？

| 信息 | 读回时检查什么 |
| --- | --- |
| 原子 | 元素、同位素、形式电荷、显式氢节点与氢数、芳香性及原子映射号。写出顺序可以变化。 |
| 键 | 两端的原子、键类型、芳香性和配位键的给体→受体方向。 |
| 三维坐标与电子标注 | 普通 SMILES 无法保存坐标或全部 MolGR 电子属性。需要后续使用这些信息时请保留原 RDKit 分子；RDKit 读回时推断的自由基数也不属于默认校验项。 |

即使共振等价，读回时的键级变化仍会影响校验。比较独立来源的图请用[图等价判定](evaluator-contract.zh-CN.md)。

<details class="rule" markdown="1">
<summary>为什么一些金属配位在输出中写成普通键？</summary>

为满足 RDKit 价态表，部分给体→金属配位键会转为普通单键。此时给体形式电荷加 1，金属减 1，总电荷不变。校验以转换后的图为准。[回归测试](../tests/test_smiles_roundtrip.py)

</details>

## 校验失败时

直接读写或校验失败会抛出 `molgr.SmilesRoundtripError`。`str(error)` 给出原因。原子字段改变时，`error.details` 可包含源原子编号（从 1 开始）、字段名和前后值。

启用自动校验后，默认按接口处理失败。

- 单图接口通过 `ReconstructionError.diagnostics` 报告 `SMILES_ROUNDTRIP_FAILED`，阶段为 `rdkit.smiles_roundtrip`。
- 多候选接口跳过失败图，继续检查下一张。
- 批处理将诊断写入该项的 `status`，继续处理其他请求。

标有 `suspicious_fallback` 的图需单独复核。[重建 API](reference/api.zh-CN.md#诊断与失败策略) · [读写与校验实现](../src/molgr/utils/smiles.py)
