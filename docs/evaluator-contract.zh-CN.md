# 图等价判定

用 `evaluate_equivalence(mol1, mol2)` 比较两个 RDKit 分子图。它先寻找原子之间的对应关系，再检查连接、形式电荷和电子分配。两种画法若能通过受支持的共振迁移相互转换，也可以判为等价。[English](evaluator-contract.md)

## 读取判定结果

例如，下面两种乙酰胺的画法保留了相同的原子和氢连接，但双键与形式电荷的位置不同。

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

`check_equivalence(...)` 返回 `(bool, result)`，后两种判定的布尔值均为 `False`。做评测时请保存 `result.decision`，这样可以分别统计失配和无法判定。

## 配位键与立体化学

默认比较忽略金属相连的边和立体标记。若要核对配位环境，请显式要求保留金属连接。下面的两个输入只相差一个 N→Cu 接触。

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

比较器读取已有标记，坐标不用于重新推断立体化学。支持四面体、双键顺反、平面四方、三角双锥和八面体标记。忽略金属连接时也跳过依赖这些边的立体标记；同位素、金属元素与规范化后的金属形式状态仍参与比较。

<details class="rule" markdown="1">
<summary>两侧的自由基数不同，能直接判断失配吗？</summary>

RDKit 可能为低价原子推断自由基数，MolGR 也可以显式标记未配对电子。比较器区分“已知为零”和“没有标注”。在受支持的卡宾或金属 Lewis 表示间，它先按约定整理局部键和电子分配，再核对同一映射上的标记。单看片段的自由基总数不足以判定失配。

</details>

## 共振与搜索预算

比较器固定原子骨架和氢的连接位置，在局部改变键级、形式电荷和自由基位置。它可以比较酰胺的不同共振式；把氢从一个原子移到另一个原子的互变异构过程超出这些规则。达到搜索上限而仍未找到等价证据时，应保留 `inconclusive`。

| 参数 | 默认值 | 限制的工作量 |
| --- | ---: | --- |
| `max_resonance` | `5000` | 两侧合计最多生成该值两倍的状态。不同区域、映射与重试共用预算，默认总计 10,000 个状态。 |
| `max_resonance_steps` | `24` | 每个区域中，连接两侧状态的路径最多包含多少步迁移。 |
| `max_mappings` | `None` | 最多检查多少个完整原子映射。默认对应 10,000 个。 |
| `max_mapping_nodes` | `100000` | 枚举映射时最多访问的搜索节点数，包括尚未完成的分配。 |

输入规模上限为 4,096 个原子，包含展开的氢。直接匹配成功的图可以在不展开共振搜索的情况下返回结果。

<details class="rule" markdown="1">
<summary>怎样核对一次判定的依据？</summary>

- `reason` 概括判定原因，`invariants` 记录总电荷、元素组成等必须满足的条件，`contradictions` 列出发现的矛盾。
- `atom_mapping` 按左图原子顺序给出对应的右图编号，从 0 开始，使用已展开氢的图。`resonance_witness` 可记录两侧如何逐步到达同一电子分配，两侧的原子编号均用左图表示。
- `bounded_search` 和 `native_stats` 提供已尝试的状态、映射与停止原因。缺失的电子标注按未知处理；双方都提供的电子标注才可相互核对。

[判定接口](../src/molgr/utils/equivalence.py) · [用共振路径复核结果的测试](../tests/test_equivalence_native.py)

</details>

若要检查同一个分子写成 SMILES 后是否丢失了某条键、显式氢或配位键方向，请使用[SMILES 往返校验](smiles-roundtrip.zh-CN.md)。
