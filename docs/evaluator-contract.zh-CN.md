# 图等价判定

`evaluate_equivalence(mol1, mol2)` 在原子映射下比较两个 RDKit 分子图的连接、形式电荷和电子分配，允许受支持的共振迁移。[English](evaluator-contract.md)

## 读取判定结果

两种乙酰胺共振式的氢连接相同，双键和形式电荷位置不同。

```python
from rdkit import Chem
from molgr.utils.equivalence import evaluate_equivalence

left = Chem.MolFromSmiles("CC(=O)N")
right = Chem.MolFromSmiles("CC([O-])=[NH2+]")
result = evaluate_equivalence(left, right)
print(result.decision.value)  # equivalent
```

| `decision.value` | 含义 | 常见情形 |
| --- | --- | --- |
| `equivalent` | 找到了满足所选条件的原子映射，必要时也找到了共振路径。 | 同一张图使用不同原子编号；上例中的两种共振式。 |
| `not_equivalent` | 找到了与所选条件矛盾的证据。 | 元素、同位素或总电荷不同，或无法对应原子连接关系。 |
| `inconclusive` | 在当前输入、规则和预算下无法判定。 | 搜索达到上限、输入含不支持的查询原子，或要求比较的立体信息缺失。 |

`check_equivalence(...)` 返回 `(bool, result)`。失配和未决都返回 `False`，需用 `result.decision` 区分。

## 配位键与立体化学

默认忽略与金属相连的边和立体标记。下面两图仅相差一条 N→Cu 键。

```python
from rdkit import Chem
from molgr.utils.equivalence import evaluate_equivalence

bound = Chem.MolFromSmiles("N->[Cu]")
separate = Chem.MolFromSmiles("N.[Cu]")
print(evaluate_equivalence(bound, separate).decision.value)  # equivalent
result = evaluate_equivalence(bound, separate, ignore_metal_coordination_bonds=False)
print(result.decision.value)  # not_equivalent
```

| 选项 | 默认值 | 何时修改 |
| --- | --- | --- |
| `ignore_metal_coordination_bonds` | `True` | 设为 `False` 要求同一原子映射保留金属与配体及金属之间的连接。金属键的原始键级和方向仍按比较器的 Lewis 表示规则处理。 |
| `use_chirality` | `False` | 设为 `True` 比较已有的立体标记。两侧标记齐全且所有可行映射都矛盾时可判为失配；一侧有标记、另一侧缺失时可能无法判定。 |

仅比较已有的四面体、双键顺反、平面四方、三角双锥和八面体标记，不从坐标推断。忽略金属连接时跳过依赖这些边的标记，仍核对同位素、金属元素和规范化后的金属形式状态。

<details class="rule" markdown="1">
<summary>两侧的自由基数不同，能直接判断失配吗？</summary>

RDKit 可为低价原子推断自由基数，MolGR 可显式标注未配对电子。缺失标注视为未知，只有双方均标注时才比较。对受支持的卡宾和金属表示，先规范化局部键和电子分配，再按原子映射核对。仅凭片段自由基总数无法判定失配。

</details>

## 共振与搜索预算

共振迁移只改变局部键级、形式电荷和自由基位置，保持骨架与氢连接不变。涉及氢迁移的互变异构超出范围。搜索预算耗尽仍无结论时返回 `inconclusive`。

| 参数 | 默认值 | 限制的工作量 |
| --- | ---: | --- |
| `max_resonance` | `5000` | 两侧合计最多生成该值两倍的状态。不同区域、映射与重试共用预算，默认总计 10,000 个状态。 |
| `max_resonance_steps` | `24` | 每个区域中，连接两侧状态的路径最多包含多少步迁移。 |
| `max_mappings` | `None` | 最多检查多少个完整原子映射。默认对应 10,000 个。 |
| `max_mapping_nodes` | `100000` | 枚举映射时最多访问的搜索节点数，包括尚未完成的分配。 |

输入最多 4,096 个原子（含展开的氢）。直接匹配时跳过共振搜索。

<details class="rule" markdown="1">
<summary>怎样核对一次判定的依据？</summary>

- `reason` 概括判定原因，`invariants` 记录总电荷、元素组成等必须满足的条件，`contradictions` 列出发现的矛盾。
- `atom_mapping` 按左图原子顺序给出对应的右图编号，从 0 开始，使用已展开氢的图。`resonance_witness` 可记录两侧如何逐步到达同一电子分配，两侧的原子编号均用左图表示。
- `bounded_search` 和 `native_stats` 记录已尝试的状态、映射及停止原因。

[判定接口](../src/molgr/utils/equivalence.py) · [用共振路径复核结果的测试](../tests/test_equivalence_native.py)

</details>

检查 SMILES 读写是否保留键、显式氢和配位方向，见 [SMILES 往返校验](smiles-roundtrip.zh-CN.md)。
