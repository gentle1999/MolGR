# 重建 API

单个 XYZ 用 `xyz_to_rdmol`，一批 XYZ 用 `iter_xyz_to_rdmol_batch`。两者都接收坐标、总电荷和自旋多重度，成功时得到带原始三维坐标的 RDKit 分子。[完整重建示例](../tutorials/first-reconstruction.zh-CN.md) · [English](api.md)

## 单分子重建

从 `molgr.interface` 导入 `xyz_to_rdmol`。`*` 后的选项必须按名称传入。[接口实现](../../src/molgr/interface.py)

```text
xyz_to_rdmol(xyz_block, total_charge=0, spin_multiplicity=1, *,
             backend="cpp", make_dative_bonds=True,
             make_stereochemistry=True, kekulize=True, config=None) -> Chem.Mol
```

| 输入参数 | 类型与默认值 | 传入什么 |
| --- | --- | --- |
| `xyz_block` | `str`，必填 | 一帧 XYZ 的全文，依次为原子数、注释和坐标行。坐标单位为 Å，须包含所有原子，包括氢。 |
| `total_charge` | `int`，`0` | 整个体系的净电荷，包括金属、配体和所有断开的片段。正值表示移去电子。 |
| `spin_multiplicity` | `int`，`1` | 正整数多重度 `2S + 1`。搜索以多重度减一作为未配对电子目标数。 |

调用方单独传入电荷与多重度，XYZ 注释只作说明。设电子总数 N 为各原子核电荷数之和减去总电荷，多重度为 M。搜索要求 N ≥ 0、1 ≤ M ≤ N + 1，且 N 与 M − 1 同奇偶。单重态的目标是零个未配对电子，无法用这个参数单独指定反铁磁耦合的局域自由基对。[模型与适用范围](../explanation/reconstruction-model.zh-CN.md)

**以下参数只能按名称传入**，单分子和批量接口共用。

| 选项 | 默认值 | 对结果的影响 |
| --- | --- | --- |
| `backend` | `"cpp"` | 可选 C++ 后端 `"cpp"` 或 Python 后端 `"python"`。 |
| `make_dative_bonds` | `True` | 根据给体电子状态和三维几何补充金属–配体接触；桥联给体可连到多个金属。False 跳过这一步。 |
| `make_stereochemistry` | `True` | 配位处理之后，根据输入几何赋予立体标记。False 跳过三维赋值，仍会处理芳香性。 |
| `kekulize` | `True` | 保留局域整数键级；设为 `False` 可使用 RDKit 芳香键表示。 |
| `config` | `None` | 默认使用包级 `molgr.CONFIG`；传入独立的 `MolGRConfig` 可限定本次调用的设置。 |

### 返回值与配位处理

成功时返回的 `Chem.Mol` 保留 XYZ 的原子顺序、显式氢节点和输入构象。下面的平面四方铂配合物同时检查原子索引、三维构象和配位键类型。

```python
from rdkit import Chem
from molgr.interface import xyz_to_rdmol

xyz = """5
[PtCl4]2-
Pt  0.0  0.0  0.0
Cl  2.3  0.0  0.0
Cl  0.0  2.3  0.0
Cl -2.3  0.0  0.0
Cl  0.0 -2.3  0.0
"""
mol = xyz_to_rdmol(xyz, total_charge=-2, spin_multiplicity=1)
print(mol.GetNumAtoms(), mol.GetAtomWithIdx(0).GetSymbol(), mol.GetConformer().Is3D())
print(sum(b.GetBondType() == Chem.BondType.DATIVE for b in mol.GetBonds()))
```

```text
5 Pt True
4
```

同一输入传入 `make_dative_bonds=False` 时返回五个原子、零条键。对已有 RDKit 分子，可用 `molgr.make_dative_bond(rdmol, extra_tolerance=None, *, config=None)` 单独执行配位处理。它需要含显式氢的分子图、电子分配和以 Å 为单位的构象。含金属时在副本上处理，无金属时返回原对象。

给体的键方向影响可接近的位置。腈氮沿键轴向外给电子，膦可从三角锥敞开的一面给电子，醚氧有两个可选方向。竞争同一方向的金属先按方向吻合程度、再按距离排序。显式指定 `extra_tolerance`（Å）会覆盖配置中的距离容差。[配位后处理实现](../../src/molgr/utils/post_process.py)

## 有序候选图

从 `molgr` 或 `molgr.interface` 导入 `xyz_to_rdmol_candidates`。坐标、电荷、多重度和后处理选项与单图接口相同。默认返回逐个产出 `Chem.Mol` 的一次性生成器。调用时后端搜索候选池并选出首名。迭代时后端逐名推进排序并导出原始图，经过 RDKit 转换、后处理和去重后交付。两个后端都在取得指定数量的有效图后停止。提前结束时可用 `graphs.close()` 释放剩余排序状态。可用 `next(graphs, None)` 取首图，或用 `list(graphs)` 保存剩余结果以便索引。传入 `return_score_details=True` 时，每项都是可解包为 `(mol, details)` 的 `RankedCandidate` 命名元组。两个后端均用冻结的 `CandidateScoreDetails` dataclass 返回诊断。可以按属性读取，也可以用 `dataclasses.asdict(details)` 递归导出。评分记录兼容按键只读访问。

```python
from molgr import xyz_to_rdmol_candidates

xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
graphs = xyz_to_rdmol_candidates(xyz, spin_multiplicity=2, top_k=3)
rows = xyz_to_rdmol_candidates(xyz, spin_multiplicity=2, top_k=3, return_score_details=True)
for row in rows:
    print(row.details.rank, row.details.selection_round, row.mol.GetNumAtoms())
    for metal in row.details.trace.metal_states:
        print(metal.atom_index, metal.symbol, metal.formal_charge, metal.unpaired_electrons)
```

```text
1 1 3
1 Cu 2 1
2 2 3
1 Cu 1 0
3 3 3
1 Cu 0 1
```

`top_k=None` 返回默认搜索范围内的全部有效图。正整数 `top_k=k` 至多返回 k 幅有效且不同的图，顺序与取完时一致。无金属体系计算固定的有机排序键，按需从堆中取出下一名。含金属体系的搜索与排序分四步。

1. 在第一个有解的搜索层，生成并评分金属–配体组合。每个金属原子的形式价态及未成对电子数共同确定一组，同一组可以有多幅键级或电子位置不同的配体图。
2. 每组选配体代表图时，先比较端位亚硝酰（NO）的几何罚分。各组代表之间按排序键逐项比较，前三项依次为结构冲突、NO 几何罚分和电荷局域化超容差标志。力场分参与较后的比较。首轮按配体自旋、单重态中心和芳香性建立分组参照，记录各参照图的电荷罚分和金属形式电荷。后续轮次按当前配体图的分组查用首轮参照。移去胜者仍可能改变结构冲突和共轭缺口。
3. 需要下一张原始图时，后端移去上一轮胜者，只更新其所在组的代表图，再进行组间比较。
4. Python 按该顺序将原始图转为 RDKit 分子，按配置完成后处理，再按 XYZ 原子序号上的键、键级、形式电荷和电子标签去重。只有通过检查且首次出现的图占一个输出名次。取满 k 幅即停止排序和后处理。若所有图都被淘汰，生成器不产出分子。

两个后端都按固定判据确定金属分配组内的顺序，完全平局保留原始顺序。C++ 在未请求诊断时先选每组的最优成员，需要递补时才排序该组的剩余成员。Python 和开启诊断的 C++ 预先排好组内顺序。C++ 按需计算几何、局部冲突、配体结构和能量。Python 在一次重建内缓存每个定型配体的有机排序键和图键，供共享该配体的金属组合与诊断导出复用。同一组代表连续参与多轮比较时，Python 还会复用从该图和金属分配识别的几何位点。某个位点是否有支持它的伙伴，以及由此产生的冲突数，按当轮代表重新计算。每轮取走胜者后，胜出组沿已排好的顺序递补。只剩一个组且未请求诊断时，直接按组内顺序输出。请求诊断时仍按当轮代表集合记录组间比较值。跨组排序键按零起始编号：第 0 项是含伙伴修正的总冲突，第 3–7、9 项是相对于当前代表池最高值的缺口，这些值逐轮更新。对同一候选，第 1、2、8、10–12 项固定。新代表用自己的配体电子态查首轮电荷参照，已完成的参照比较可供后续轮次复用。

例如，仓库的 ABAGAM 钯配合物在默认设置下有 9 幅不同输出图。前三幅对应原始第 1、2、5 轮。取完 `top_k=3` 只需对前 5 幅原始图做 RDKit 后处理。该例第 1 名和第 9 名的有机力场分均约为 766.14，可见单独按这一列无法恢复名次。[ABAGAM 坐标](../../tests/data/tmqmg/reconstruction/ABAGAM.xyz)

| 字段 | 含义 |
| --- | --- |
| `rank`、`selection_round` | 均从 1 开始。前者是有效输出中的名次，后者是后处理和去重前的排序轮次。若较早的图被淘汰或与已有图重复，轮次可以跳号。 |
| `score`、`selection_key` | 有机骨架力场评分，以及本轮用于逐项比较的数值元组。力场评分仅是其中一项。金属候选的部分比较值取决于当轮剩余的代表图。 |
| `organic_selection_key`、`graph_tie_break_key` | 配体自身的排序元组及用于打破平局的带原子编号的图键。无金属时，`organic_selection_key` 就是 `selection_key`。 |
| `ligand_metrics` | 配体各评分项的具名数值，包括形式电荷绝对值和、芳香性和共轭指标。含金属时也记录同一金属态组合内选择代表配体所用的局部罚分。 |
| `metal_metrics` | 含金属时返回 dataclass，无金属时为 `None`。记录当轮的组合编号 `combination_index`、结构冲突分 `metal_discordance_count`、固定电荷参照的组合编号和罚分，以及当轮各项缺口。 |
| `trace` | 记录后端、配体目标电荷和目标未成对电子数、配体和金属的处理阶段，以及各金属在该候选中的电子分配。每个金属记录包含从 0 开始的 XYZ 原子索引、元素、形式电荷和未成对电子数。 |

未记录的评分项为 `None`，取值为零的评分项保留数值零。各项比较的优先级见[搜索与排序规则](../architecture/search-rules.zh-CN.md)。

## 批量重建

从 `molgr` 导入以下两个入口。请求对象可以省略电荷和多重度；用普通序列表示请求时必须给出全部三个值。

```text
ReconstructionBatchRequest(xyz_block, total_charge=0, spin_multiplicity=1, request_id=None)
iter_xyz_to_rdmol_batch(requests, *, backend="cpp", max_workers=None,
                       queue_size=16, ordered=False, make_dative_bonds=True,
                       make_stereochemistry=True, kekulize=True, config=None,
                       raise_on_error=False) -> Iterator[ReconstructionBatchResult]
```

请求对象的可选字段 `request_id` 接受样本编号或文件路径字符串。通过 `item.request.request_id` 可定位成功或失败的输入。启用 `raise_on_error=True` 后，单项异常的 `exc.request` 保留完整请求。

下面连续提交两个氯离子请求。第一个多重度与电子数不符，第二个仍可返回分子。

```python
from molgr import ReconstructionBatchRequest, iter_xyz_to_rdmol_batch

xyz = "1\nchloride\nCl 0 0 0\n"
requests = [ReconstructionBatchRequest(xyz, -1, 2), (xyz, -1, 1)]
for request, molecule, status in iter_xyz_to_rdmol_batch(requests, ordered=True):
    if status is None:
        print(request.spin_multiplicity, molecule.GetNumAtoms())
    else:
        print(request.spin_multiplicity, status.code.value)
```

```text
2 INVALID_ELECTRONIC_TARGET
1 1
```

| 批量参数 | 默认值 | 行为 |
| --- | --- | --- |
| `requests` | 必填 | 有限可迭代对象。每项可以是请求对象或 `(xyz_block, total_charge, spin_multiplicity)` 三元组。 |
| `max_workers` | `None` | C++ 按配置选择工作线程数，也可指定正整数。Python 串行执行，接受 `None` 或 `1`。 |
| `queue_size` | `16` | C++ 结果队列的容量，至少为 1。调度前会先读取全部请求，大输入集应分块提交。 |
| `ordered` | `False` | C++ 默认按完成顺序返回；设为 `True` 可保持输入顺序。Python 总是按输入顺序处理。 |
| `raise_on_error` | `False` | 默认将单项失败写入该项的 `status`；设为 `True` 时遇到失败便抛出异常。 |

`ReconstructionBatchResult` 可解包为 `(input, result, status)`，也可用别名 `.request`、`.molecule`、`.diagnostics` 读取。[分块与多进程示例](../usage/batches.zh-CN.md)

### 迭代、返回状态与异常

| `item.result` | `item.status` | 调用方如何处理 |
| --- | --- | --- |
| `Chem.Mol` | `None` | 重建成功，可使用分子。 |
| `None` | `ReconstructionDiagnostics` | 本项失败，按诊断定位输入或重建阶段。 |
| 带回退标记的 `Chem.Mol` | `ReconstructionDiagnostics` | 仅供检查初始感知图，保留失败记录。 |

`item.as_dict()` 返回含 `input`、`result`、`status` 的字典，值仍是 Python 对象。`item.as_pair()` 只返回请求与分子；应先检查状态再取二元组。

开始迭代时会检查整批的参数。不支持的后端、非正的线程数或队列容量、长度不为三的请求序列都可能引发 `ValueError`。单项重建失败才由 `raise_on_error` 控制。父进程已导入 MolGR 后再 `fork`，在子进程调用单分子接口或开始批量迭代会引发 `RuntimeError`。多进程调用使用 `spawn`。[批量接口实现](../../src/molgr/batch.py)

### 多候选批处理

从 `molgr` 导入 `iter_xyz_to_rdmol_candidates_batch`。它接受单图批处理的输入、调度及后处理参数，另接受 `top_k=None` 和 `return_score_details=False`。迭代得到 `RankedBatchResult(input, candidates, status)`。每个请求返回一个列表，其中每项是 `Chem.Mol`，启用评分详情时为 `RankedCandidate`。失败返回空列表及诊断，`raise_on_error=True` 则抛出带有请求的异常。[批量多候选示例](../usage/batches.zh-CN.md#批量获取每个结构的前-k-个候选)

## 配置默认值

从 `molgr` 导入 `MolGRConfig`。例如，`config = MolGRConfig()` 后设置 `config.cpp_backend.max_threads = 1`，再把 `config=config` 传给重建函数，即可为此次调用限制线程数。

<details class="rule" markdown="1">
<summary>共振搜索 · <code>resonance</code></summary>

`config.resonance` · `ResonanceConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `max_depth` | `int` | `3` | 每条共振路径允许的连续迁移步数。初次搜索最多两步，无有效候选时才加深。 |
| `limited_discrepancy_max_discrepancy` | `int` | `2` | 路径上允许的累计偏差。每步选首选分支加 0，选第二个加 1，以此类推。加大预算可在同一深度尝试更多分支。 |
| `traversal_score` | `ResonanceTraversalScore` | `'uff_lite_gain'` | 优先尝试预估改善最大的迁移（"uff_lite_gain"），或按生成顺序尝试（"input_order"）。 |
| `neighbor_radical_max_discrepancy` | `int` | `2` | 每个种子中允许通过电荷分离来处理的相邻自由基对数。小于等于零时关闭此选择；该预算独立于共振路径偏差。 |

</details>

<details class="rule" markdown="1">
<summary>原生线程与缓存 · <code>cpp_backend</code></summary>

`config.cpp_backend` · `CppBackendConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `max_threads` | `Optional[int]` | Windows 为 `1`，其他为 `None` | 自动选择工作线程时的上限。None 按硬件并行度与任务数选择。Windows 默认限制为一个线程。 |
| `enable_target_bucket_parallelism` | `bool` | `True` | 任务数达到阈值时，并行重建同一分子中相互独立的配体电荷和自旋目标。 |
| `enable_candidate_scoring_parallelism` | `bool` | `False` | 评分任务数达到阈值时，并行评估金属–配体候选。 |
| `enable_uff_atom_typing_cache` | `bool` | `False` | 复用 UFF 原子类型，减少评分时重复确定原子类型的工作。 |
| `target_bucket_parallel_threshold` | `int` | `1` | 考虑并行处理配体目标所需的最少任务数，有效下限为 1。 |
| `target_bucket_parallel_max_threads` | `Optional[int]` | `None` | 单分子内配体目标的额外线程上限。None 使用原生线程上限和任务数。 |
| `candidate_score_parallel_threshold` | `int` | `32` | 启用并行评分后，开始并行所需的评分任务数，有效下限为 1。 |

</details>

<details class="rule" markdown="1">
<summary>芳香环评分与共轭几何 · <code>organic_topology</code></summary>

`config.organic_topology` · `OrganicTopologyConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `aromatic_stability_benzene_score` | `float` | `1.0` | 中性、闭壳层全碳六元芳香环对稳定性评分的贡献。 |
| `aromatic_stability_other_ring_max_score` | `float` | `0.99` | 其他芳香环乘以环大小、杂原子、电荷和自由基因子后的单环得分上限。 |
| `aromatic_stability_ring_size_6_factor` | `float` | `0.92` | 除上述中性全碳情况以外，六个重原子的芳香环的基础因子。 |
| `aromatic_stability_ring_size_5_factor` | `float` | `0.84` | 五个重原子的芳香环的基础因子。 |
| `aromatic_stability_other_ring_size_factor` | `float` | `0.76` | 重原子数既非五也非六的芳香环的基础因子。 |
| `aromatic_stability_hetero_atom_penalty` | `float` | `0.1` | 环中每个非碳重原子从杂原子因子中扣除的量，起始值为 1。 |
| `aromatic_stability_min_hetero_factor` | `float` | `0.62` | 施加杂原子扣分后，该因子的下限。 |
| `aromatic_stability_formal_charge_penalty` | `float` | `0.16` | 每个带非零形式电荷的环原子从电荷因子中扣除的量，每个原子计一次。 |
| `aromatic_stability_min_charge_factor` | `float` | `0.5` | 施加电荷扣分后，该因子的下限。 |
| `aromatic_stability_radical_penalty` | `float` | `0.2` | 每个带未配对电子的环原子从自由基因子中扣除的量，每个原子计一次。 |
| `aromatic_stability_min_radical_factor` | `float` | `0.5` | 施加自由基扣分后，该因子的下限。 |
| `conjugation_normalized_tetrahedron_volume_tolerance` | `float` | `0.075` | 判定给体和受体共面时允许的最大四面体体积，以均方根边长的三次方归一化。越大越能容许偏离平面。 |
| `conjugation_min_plane_overlap` | `float` | `0.5` | 用于判定共轭的局部 π 平面法向夹角余弦平方的最低平均值。两个平面夹角为 45° 时取 0.5。 |

</details>

<details class="rule" markdown="1">
<summary>金属态、配位距离与评分 · <code>metal_scoring</code></summary>

`config.metal_scoring` · `MetalScoringConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `open_shell_multimetal_state_penalty_window` | `float` | `10.0` | 开壳层多金属搜索逐层放宽状态惩罚的区间宽度。0 表示一次扩展到下一个不同的惩罚值，负值在首层开放全部选项。 |
| `open_shell_multimetal_min_state_options` | `int` | `6` | 开壳层多金属搜索首层每组至少纳入的可用状态数，含边界并列项。有效下限为 1。 |
| `same_element_multimetal_unify_threshold` | `int` | `3` | 同元素金属数超过阈值且价态与自由基数选项一致时分组。负值关闭该分组。 |
| `max_mixed_valence_spread` | `Optional[int]` | `3` | 同元素金属的最高与最低指派价态之间允许的最大差值。None 或负值取消限制。 |
| `max_assignments_per_target` | `int` | `64` | 每个配体电荷与自由基目标保留的已排序金属态分配数，至少保留一项。 |
| `metal_coordination_extra_tolerance_angstrom` | `float` | `0.75` | 加到缩放后的金属与给体共价半径之和上的距离容差（Å）。 |
| `pi_dative_distance_difference_tolerance_angstrom` | `float` | `0.1` | 将配体键视为 π 给体时，两端到金属的距离差上限（Å）。 |
| `metal_access_radius_scale` | `float` | `1.0` | 缩放配位截断和遮挡检查所用共价半径的无量纲系数。 |
| `metal_access_clearance_angstrom` | `float` | `0.0` | 加到每个遮挡原子半径上的距离（Å），增大会使更多金属–给体路径判为受阻。 |
| `charge_localization_selection_margin` | `float` | `0.3` | 金属态排序中，相对于参考候选允许增加的有机电荷局域化惩罚。达到该差值可能使候选降级；较大的氧化态跳变另行检查。 |

</details>

<details class="rule" markdown="1">
<summary>金属自旋与供体几何 · <code>metal_radical_inference</code></summary>

`config.metal_radical_inference` · `MetalRadicalInferenceConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `max_considered_donors` | `int` | `6` | 用于表征金属位点的最多候选给体数，优先考虑距离最近者。 |
| `square_planar_planarity_tolerance_angstrom` | `float` | `0.45` | 将四个给体分类为平面四方时允许的最大离面距离（Å）。 |
| `trigonal_planar_planarity_tolerance_angstrom` | `float` | `0.35` | 将三个给体分类为平面三角时允许的最大离面距离（Å）。 |
| `linear_angle_min_degrees` | `float` | `150.0` | 将二配位位点分类为线形时所需的最小给体–金属–给体角度（°）。 |
| `strong_field_threshold` | `float` | `1.1` | 强场评分基准，实际评分须达到此值加上模糊区间余量。 |
| `weak_field_threshold` | `float` | `0.75` | 弱场评分基准，实际评分须低于或等于此值减去模糊区间余量。 |
| `field_ambiguity_margin` | `float` | `0.1` | 加到强场基准、从弱场基准中扣除的评分余量，越大则难以明确分类的区间越宽。 |

</details>

<details class="rule" markdown="1">
<summary>返回前校验与失败处理 · <code>interface</code></summary>

`config.interface` · `PythonInterfaceConfig`

| 字段 | 类型 | 默认值 | 含义 |
| --- | --- | --- | --- |
| `reconstruction_failure_policy` | `ReconstructionFailurePolicy` | `'raise'` | 默认 "raise" 抛出重建异常；"return_suspicious" 允许在指定失败阶段返回标记的初始感知图。单分子的输入校验失败始终抛出异常。 |
| `require_smiles_roundtrip` | `bool` | `False` | 返回前用显式氢 SMILES 往返校验原子和键标签。按坐标赋予的立体标记保留在原图上，若需验证其序列化，应另外指定 check_stereochemistry=True。 |

</details>

多 worker 的 C++ 批处理在分子之间并行，关闭每个分子内部的配体目标并行与评分并行。单 worker 时沿用本次配置。

## 诊断与失败策略

电子目标校验先于后端搜索。以下调用会在输入阶段抛出带诊断的异常，即使打开回退也会在单分子入口抛出异常。

```python
from molgr import ReconstructionError
from molgr.interface import xyz_to_rdmol

try:
    xyz_to_rdmol("1\nH atom\nH 0 0 0\n", spin_multiplicity=1)
except ReconstructionError as exc:
    print(exc.diagnostics.code.value, exc.diagnostics.stage)
```

```text
INVALID_ELECTRONIC_TARGET input.electronic_state
```

默认 `interface.reconstruction_failure_policy="raise"`。单分子重建失败时，捕获 `ReconstructionError`（继承自 `ValueError`），读取 `.diagnostics.code`、`.stage` 和 `.message`。无效后端等调用参数错误也可能直接抛出 `ValueError`。[处理异常的示例](../usage/diagnostics.zh-CN.md)

| 出错位置 | 诊断代码 |
| --- | --- |
| XYZ 解析或电子目标校验 | `INVALID_XYZ`、`INVALID_ELECTRONIC_TARGET` |
| 金属态不可达、缺少有效有机候选或金属候选全被排除 | `NO_REACHABLE_METAL_STATE`、`NO_VALID_ORGANIC_CANDIDATE`、`ALL_METAL_CANDIDATES_REJECTED` |
| 输出约束、后端异常或未细分的重建失败 | `OUTPUT_INVARIANT_BROKEN`、`BACKEND_EXCEPTION`、`NO_VALID_RECONSTRUCTION` |
| RDKit 后处理或 SMILES 读回检查 | `RDKIT_POSTPROCESS_FAILED`、`SMILES_ROUNDTRIP_FAILED` |

诊断还提供 `backend`、`counts`、`details`、`cause_type` 和 `cause_message`。用 `.as_dict()` 或 `.as_json()` 可保存完整记录。

若诊断涉及金属评分，按[规则索引](../architecture/search-rules.zh-CN.md#规则索引)查找相应的几何和电子判据。例如，[`metal_pyramidal_pn_geometry_conflict_count`](../architecture/search-rules.zh-CN.md#rule-cyclic-rpn2) 对应环状 RPN₂ 的几何冲突。

未识别的失败策略会在需要处理失败时引发 `ValueError`。选择 `"return_suspicious"` 时，可回退的失败会返回 Open Babel 初始感知图，带有 `_MolGRReconstructionStatus="suspicious_fallback"` 标记，供人工复核。单分子输入校验失败仍抛出异常。显式设置 `config.interface.require_smiles_roundtrip = True` 后，MolGR 会在返回前检查最终图的序列化。[SMILES 往返校验](../smiles-roundtrip.zh-CN.md)

检测回退图可用 `mol.HasProp("_MolGRReconstructionDiagnostics")`。对应属性保存诊断 JSON，可用 `mol.GetProp("_MolGRReconstructionDiagnostics")` 读取，另可通过 `_MolGRReconstructionFailureCode` 与 `_MolGRReconstructionFailureStage` 单独读取错误代码和阶段。

## 安装与版本

安装命令为 `pip install molgr`。两个后端都使用原生扩展和 Open Babel。源码安装、平台依赖与配置字段可分别查阅[构建指南](../development/DEVELOPMENT.zh-CN.md)、[包依赖](../../pyproject.toml)和[配置定义](../../src/molgr/config.py)。

要核对本机安装版本的接口，在 Python 中导入函数后运行 `help(xyz_to_rdmol)` 或 `help(iter_xyz_to_rdmol_batch)`。
