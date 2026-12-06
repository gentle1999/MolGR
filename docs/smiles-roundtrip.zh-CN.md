# SMILES 往返校验

设置 `config.interface.require_smiles_roundtrip = True` 后，MolGR 会在重建结束时把分子图写成 SMILES，再用当前安装的 RDKit 读回。校验按写出时的原子对应关系逐项核对，确认显式氢、键级和配位键方向都保留下来。[English](smiles-roundtrip.md)

**0.1.11 新增** · `mol_from_smiles` 和 `validate_smiles_roundtrip`。

## 写出并读回

`validate_smiles_roundtrip(mol)` 返回已经过校验的 SMILES 字符串，`mol_from_smiles(text)` 将字符串读为 RDKit 分子。下面的水分子用两个独立的 `[H]` 节点表示氢，读回后仍有三个原子。

```python
from molgr import mol_from_smiles, validate_smiles_roundtrip

water = mol_from_smiles("[H]O[H]")
text = validate_smiles_roundtrip(water)
restored = mol_from_smiles(text)
print(restored.GetNumAtoms(), restored.GetNumBonds())  # 3 2
```

重建返回的分子已包含全部氢。传入其他 RDKit 分子时也需要满足这一条件，例如 SMILES `O` 中的两个隐式氢需要先展开成原子节点。原子上的氢计数（如 `[NH]` 中的 H）也需要展开。

## 选择键与立体标记的表示

| 选项 | 默认值 | 使用方式 |
| --- | --- | --- |
| `kekulize` | `True` | 重建、校验和读回使用同一设置。`True` 保留局域整数键级，读回时跳过芳香性重新赋值；`False` 使用 RDKit 的芳香键表示与常规芳香性感知。两种模式都保留显式氢。 |
| `check_stereochemistry` | `False` | 仅用于 `validate_smiles_roundtrip`。设为 `True` 会额外核对映射后的四面体、双键及受支持的配位立体标记。 |
| `config.interface.require_smiles_roundtrip` | `False` | 控制重建返回前是否自动执行图校验。单独调用校验函数时始终执行检查。 |

重建参数 `make_stereochemistry=True` 根据三维坐标给原分子赋予立体标记。若要判断这些标记经过 SMILES 传递后能否恢复，可对该分子调用 `validate_smiles_roundtrip(mol, check_stereochemistry=True)`。

## 哪些信息能保留？

| 信息 | 读回时检查什么 |
| --- | --- |
| 原子 | 元素、同位素、形式电荷、显式氢节点与氢数、芳香性及原子映射号。写出顺序可以变化。 |
| 键 | 两端的原子、键类型、芳香性和配位键的给体→受体方向。 |
| 三维坐标与电子标注 | 普通 SMILES 无法保存坐标或全部 MolGR 电子属性。需要后续使用这些信息时请保留原 RDKit 分子；RDKit 读回时推断的自由基数也不属于默认校验项。 |

同一个结构可以有多种共振画法。若读回时某条键的键级改变，即使两种画法共振等价，仍会影响往返校验。要比较两个独立来源的分子图，可使用[图等价判定](evaluator-contract.zh-CN.md)。

<details class="rule" markdown="1">
<summary>为什么一些金属配位在输出中写成普通键？</summary>

MolGR 根据当前 RDKit 的元素价态表处理部分金属受体，使最终表示能通过 RDKit 的价态检查。例如，对于需要转换的受体，一条给体→金属的配位单键可写成普通单键，同时给体形式电荷增加 1、金属形式电荷减少 1。总电荷守恒，金属上的形式电荷取决于所用画法。往返校验核对的是处理后的这张图。[配位表示与读回的回归测试](../tests/test_smiles_roundtrip.py)

</details>

## 校验失败时

直接调用读取或校验函数会抛出 `molgr.SmilesRoundtripError`。`str(error)` 给出原因；若检测到原子字段改变，`error.details` 可包含从 1 开始的源原子编号、字段名及前后值。

启用自动校验后，单图接口按默认失败策略通过 `ReconstructionError.diagnostics` 报告校验失败，代码为 `SMILES_ROUNDTRIP_FAILED`，阶段为 `rdkit.smiles_roundtrip`。多候选接口会跳过未通过校验的图，继续查找后续候选。批处理默认把诊断放入失败项的 `status`，并继续处理其他请求。标记为 `suspicious_fallback` 的回退图需要单独复核。[重建 API](reference/api.zh-CN.md#诊断与失败策略) · [读写与校验实现](../src/molgr/utils/smiles.py)
