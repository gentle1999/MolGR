# 数据集评测协议

七种方法分别重建同一组 **560,384 个结构**。每个结构先限时 **10 秒**从坐标重建分子图，再限时 **5 秒**与该结构的参考图比较。匹配率按数据集分别计算。[评测结果与汇总数据](../../docs/benchmarks/results.zh-CN.md) · [复现命令](README.zh-CN.md) · [English](protocol.md)

## 数据集

| 数据集 | 评测对象 | 合格结构数 |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | 有机小分子，每个母分子取一个构象 | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | 药物样分子，每个抽中的母分子取一个构象 | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | 硼自由基参与卤原子转移反应的各个组分，按结构去重 | 8,898 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected) | 有 Lewis 参考图的单重态过渡金属配合物 | 72,040 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | 含碳双重态自由基碎片 | 246,323 |

表中数量就是各数据集的评分分母。只有参考图合格（`valid`）的输入才进入重建队列。某种方法重建失败或超时，该输入仍计入它的分母。自旋未确定或参考图被排除的输入另计入覆盖统计。[核对各数据集的分母（CSV）](../../docs/benchmarks/results.csv)

## 参考答案与构象口径

### GEOM-QM9 和 GEOM-Drugs

**参考图取自所选构象。** 部分构象发生了解离，连接关系可能已与母分子不同。评分使用该构象随附的 RDKit 分子图（`rd_mol`），按母分子 SMILES 分组汇总。这些参考图由 xyz2mol 赋值，解读同源算法的匹配率时应考虑这一点。[GEOM 官方示例](https://github.com/learningmatter-mit/geom/blob/master/tutorials/02_loading_rdkit_mols.ipynb)

**每个母分子取一个构象。** 两套数据的随机种子均为 `20261125`。对选中的母分子，用数据集名、种子和归档路径计算哈希，再用拒绝采样等概率选取一个构象。两套数据选择母分子的方式不同。

- **QM9** 按归档顺序遍历所有母分子，保留每个抽中构象的参考图状态。共抽取 133,232 个构象，其中 133,123 个可评分。
- **Drugs** 将 `summary_drugs.json` 中去重后的 pickle 路径按带种子的 SHA-256 排序。遇到文件缺失、构象集为空或抽中构象的参考图不合格，就顺延一项，直至选满 100,000 个母分子。

**电荷和自旋。** 总电荷取自数据源。源图有零个或一个形式自由基电子时，分别推定为单重态或双重态。有多个自由基电子时，仅凭源图无法确定自旋耦合，多重度记为未确定。

<details class="rule" markdown="1">
<summary>如何用输入索引找回一个构象？</summary>

两个索引均为 gzip 压缩的 CSV，行序与输入库一致。筛选 `reference_status` 为 `valid` 的记录，在固定发布归档中打开 `archive_member` 指定的 pickle，然后读取 `entry["conformers"][conformer_index]["rd_mol"]`。[QM9 输入索引](manifests/geom-qm9.csv.gz) · [Drugs 输入索引](manifests/geom-drugs.csv.gz)

| 字段 | 如何解读 |
| --- | --- |
| `archive_parent_index` | 母分子在子集中的编号，从 0 开始，按 tar 的物理顺序只计算该子集的普通 `.pickle` 文件。 |
| `conformer_index` | 构象在母分子发布的 `conformers` 列表中的位置，从 0 开始。 |
| `case_id` | SQLite 输入编号，从 1 开始。 |
| `source_geom_id` | 发布者赋予该构象的 `geom_id`。 |
| `sample_rank`（仅 Drugs） | 资格筛选和母分子去重前的排名，从 1 开始。跳过的候选会留下空号。 |

每个入选构象保留原始坐标、能量、简并度、来源 ID 和统计权重。合格参考图中的 RDKit 查询原子若只指定一个确切元素，评分时可转为该元素的普通原子。源图与评分图各自保留哈希值。

</details>

### BorylXAT-DB

**按组分重建。** Zenodo v2 的 `BorylXAT-DB.db` 为每条反应提供四个独立优化的组分。反应物是硼自由基配合物（`complex_r`）和含氯底物（`Cl`），产物是硼氯配合物（`complex_p`）和碳自由基（`c_radical`）。每个组分取自身 `GS_OPT` 优化的最后一帧，相同结构键只计一次。

**按反应映射确定参考图。** 从带原子映射的反应 SMILES 中追踪由碳转移到硼的氯，找到对应组分的片段，并核对两侧的每个原子，包括显式氢。坐标保留原始原子顺序，图比较允许原子重排。反应标注缺失或冲突的结构单列为无法判定。

### tmQMg-Corrected

采用 `v2026-11-23` 发布版给出的参考资格、输入多重度和原生 Lewis 参考图。金属配合物可能存在自旋耦合，因此直接使用发布的多重度。74,547 个输入中有 72,040 个进入评测，发布版排除的 2,507 个另行统计。[固定发布版与排除分类](README.zh-CN.md#tmqmg-corrected)

### BDE

**从优化结构中筛选双重态碎片。** 在 St. John 等人发布的 SDF 中，保留含碳、键表标有一个未配对电子、各原子自旋密度（`AtomSpins`）之和与 1 相差不超过 0.0001 的记录。闭壳层母分子和无碳碎片均在筛选时排除。

**输入和参考取自同一条 SDF 记录。** 适配器读取含全部显式氢的坐标、SDF 形式总电荷和双重态多重度，各算法按接口取用。评分使用该记录的键表。

## 重建方法

各方法收到相同的元素和坐标。表中列出坐标以外的输入，以及最终交给评分器的分子图。MolGR 的两个后端分别计分，xyz2mol_tm 按元素为每个结构选择一个入口。[适配器源码](../smiles_xyz_benchmark/methods)

| 方法 | 额外输入 | 重建与输出 |
| --- | --- | --- |
| [MolGR C++ / Python](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4) | 总电荷、多重度 | 联合搜索金属形式电荷与配体结构，返回 RDKit 分子。 |
| [RDKit DetermineBonds](https://www.rdkit.org/docs/source/rdkit.Chem.rdDetermineBonds.html) | 总电荷、碎片赋值模式 | 用基于 xyz2mol 的 C++ 实现分配连接关系和键级。报错后若保留了中间图，该图也参与评分。 |
| [Open Babel](https://openbabel.org/docs/FileFormats/XYZ_cartesian_coordinates_format.html) | 仅用坐标和元素 | XYZ 读取器感知成键，结果转为 RDKit 分子。 |
| [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/v2) | 总电荷 | 分子 XYZ 入口 `get_molecule()` 分配原子电荷、键与配体自由基，结果转为 RDKit 分子。 |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | 总电荷、多重度 | 使用 cheminf 路径（`quick=False`）推断连接并生成带属性的图，再转为 RDKit 分子。 |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm) | 总电荷，通用入口另取碎片赋值模式 | 含上游过渡金属列表中的元素时，用扩展 Hückel 法估计配体电荷，再分配键级。其余结构走通用 xyz2mol 入口。两者均返回 RDKit 分子。 |

<details class="rule" markdown="1">
<summary>自由基赋值、显式氢和接口限制</summary>

- **中性开壳层输入**使用自由基赋值。RDKit 设置 `allowChargedFragments=False`，xyz2mol_tm 通用入口设置 `allow_charged_fragments=False`。闭壳层或带净电荷的输入使用上游的形式电荷赋值。xyz2mol_tm 每次调用单独设置价态表，自由基模式对 C、N、O 的调整只作用于当前分子。
- **显式氢**已包含在 XYZ 中，xyzgraph 输出转为 RDKit 分子时关闭隐式补氢。
- **多重度**无法传入 cell2mol 的 `get_molecule()` 和 xyz2mol_tm 的 Hückel 入口 `get_tmc_mol()`。后者返回的图含配位键，不含坐标。

独立版 xyz2mol 和 xyzgraph 的 xTB 路径未单列评测。[xyz2mol 上游实现](https://github.com/jensengroup/xyz2mol)

</details>

## 评分与计时

**怎样算匹配？** 输出图与参考图比较时允许共振等价，默认忽略立体标记和金属配位键。参考图以原生 RDKit 图和 SHA-256 保存，展示用的 SMILES 不参与还原。通用导入器核对元素组成、源电荷、电子奇偶性和形式自由基数；这些是一致性检查。使用旧版 schema 1 输入库时需重新准备数据。

**怎样计时？** 重建耗时包括适配器执行的格式转换与后处理，超时按 10 秒计。随后单独计时比较参考图。参数 `max_resonance` 的两倍是两侧合计可生成的状态上限，各区域、映射和重试共用这一预算。

| 数据与场景 | `max_resonance` | 两侧合计状态上限 | 参考图比较限时 |
| --- | ---: | ---: | ---: |
| GEOM 两套数据、BorylXAT-DB、BDE | 5,000 | 10,000 | 5 秒 |
| tmQMg-Corrected，五套数据对比 | 100,000 | 200,000 | 5 秒 |
| tmQMg-Corrected，独立发布版默认值 | 100,000 | 200,000 | 60 秒 |

## 汇总

冻结评测图按数据集展示 **匹配结构数 ÷ 合格结构数**。失配、无输出图、超时和无法判定都留在分母中。报告匹配率时，同时列出数据源排除的参考数量。

当一个母分子有多个合格构象时，通用汇总器还区分三种统计量。

| 统计量 | 计算方法 |
| --- | --- |
| 分子平均匹配率（汇总器主指标） | 先算每个母分子的构象匹配率，再对母分子取算术平均。每个母分子权重相同。 |
| 全部构象均匹配的分子比例 | 全部合格构象都匹配的母分子数 ÷ 有合格构象的母分子数。 |
| 逐构象匹配率 | 匹配构象总数 ÷ 合格构象总数。每个构象权重相同。 |

汇总器默认只生成完整运行的报告。`--allow-partial` 可查看进度，分母仍取全部合格构象，报告标记为未完成。试运行（pilot）单独标记。
