# 搜索与排序规则

[文档目录](../README.zh-CN.md) · [English](search-rules.md) · [架构总览](ALGORITHM_ARCHITECTURE.zh-CN.md)

对含金属的体系，MolGR 先列出每个金属原子可能的形式电荷和未配对电子数。选定这两个数，就得到一种**候选金属态**。每组金属态决定配体还要承担多少电荷、保留几个未配对电子。配体按这两个目标重建后，才与金属态配对评分。

无金属分子直接用输入的总电荷和“自旋多重度减一”作为目标，从[有机部分的准备与搜索](#无金属准备种子枚举与恢复层)开始。

## 规则索引

<details markdown="1">
<summary>由金属态确定配体的重建目标</summary>

- [金属价态从哪里来](#rule-where-do-candidate-metal-states-come-from)
- [配体场怎样限定自旋分支](#rule-how-does-the-ligand-field-constrain-spin)
- [金属和配体怎样分配自旋预算](#rule-how-is-the-spin-budget-shared)
- [多金属组合剪枝、分层和共享配体的条件](#rule-when-can-metal-combinations-share-a-ligand-search)

</details>

<details markdown="1">
<summary>无金属准备、种子枚举与恢复层</summary>

- [无金属图的初始建键顺序](#rule-how-is-the-initial-metal-free-graph-prepared)
- [两个氧何时可以交换单键和负电荷](#rule-when-can-the-carboxylate-oxygens-exchange-assignments)
- [何时保留额外种子](#rule-when-does-preparation-retain-another-seed)
- [四配位磷的键角、键长与种子数上限](#rule-four-coordinate-phosphorus-and-the-seed-limit)
- [BUBNUK 的结构证据](#rule-structural-evidence-for-bubnuk)
- [二配位硅的电子占据](#rule-electronic-occupation-of-two-coordinate-silicon)
- [孤立 CO / CS 的初始键级](#rule-initial-bond-order-of-isolated-co-and-cs)
- [三碳片段开启还原分支的条件](#rule-when-does-a-three-carbon-fragment-admit-a-reduced-branch)
- [相邻自由基如何组合动作](#rule-combining-choices-for-adjacent-radicals)
- [为什么保留 N/O 的未闭合种子](#rule-when-does-an-unclosed-n-o-seed-survive)
- [一个种子在哪一层停止](#rule-where-does-an-individual-seed-stop)

</details>

<details markdown="1">
<summary>共振恢复策略</summary>

- [有几条路可走时，先试哪条？](#rule-which-move-is-tried-first)
- [“加深”和“放宽”各允许多试什么？](#rule-what-do-depth-and-discrepancy-allow)
- [为什么要在整理结构前后各去重一次？](#rule-why-deduplicate-twice)
- [无金属候选的五级排序](#rule-how-are-metal-free-candidates-ranked)

</details>

<details markdown="1">
<summary>局部几何与恢复条件</summary>

- [几何判据在准备、终态校验和有效候选比较中的作用](#rule-where-does-geometry-enter-the-search)
- [含磷位点](#rule-phosphorus-centers)
- [三配位 R₂P–S](#rule-three-coordinate-r2p-s)
- [环状 RPN₂](#rule-cyclic-rpn2)
- [三角锥形 P⁺=C](#rule-pyramidal-p-c)
- [芳环及共轭配体](#rule-aromatic-rings-and-conjugated-ligands)
- [邻位双氧取代芳环](#rule-ortho-dioxygen-substituted-aryl-rings)
- [芳环上的氨基负离子与氮杂环卡宾（NHC）](#rule-ortho-amido-and-n-heterocyclic-carbene-nhc-substituents)
- [氨基取代的环戊二烯基（Cp）与茚基](#rule-amino-substituted-cyclopentadienyl-cp-and-indenyl-rings)
- [含 N–N–C–N–N 骨架的双邻苯氧基配体（formazan）](#rule-bis-ortho-phenoxy-formazans)
- [醌二亚胺](#rule-quinodiimines)
- [末端多烯胺](#rule-terminal-polyenamines)
- [含氧片段](#rule-oxygen-containing-fragments)
- [C–O 多重键](#rule-c-o-multiple-bonds)
- [C–N=O 与 C=N–O](#rule-c-n-o-and-c-n-o)
- [弯曲的 O=N⁺=O](#rule-bent-o-n-o)
- [N⁺–C(=S)–S⁻ 的电荷补偿](#rule-charge-compensation-in-n-c-s-s)
- [含 N–N 键的片段](#rule-fragments-with-an-n-n-bond)
- [链状 C–N=N–C](#rule-acyclic-c-n-n-c)
- [不对称偶氮／硫酮](#rule-asymmetric-azo-thione-units)
- [长且弯曲的 C–N⁺≡N](#rule-long-bent-c-n-n)
- [弯曲的 C=N⁺=N](#rule-bent-c-n-n)
- [短 N–N 与两侧 C–N 键长](#rule-short-n-n-and-the-two-flanking-c-n-bonds)
- [拟议的 N–N / N–O 电子转移如何预检](#rule-how-are-proposed-n-n-and-n-o-electron-transfers-checked)
- [含氮大环与折叠碳环](#rule-nitrogen-macrocycles-and-folded-carbon-rings)
- [酞菁金属偏离供体平面](#rule-phthalocyanine-metal-displacement-from-the-donor-plane)
- [四吡咯大环的 4n / 4n+2 比较](#rule-comparing-4n-and-4n-2-tetrapyrrole-circuits)
- [含六元环的 15 元含氮内环](#rule-fifteen-membered-aza-circuits-with-a-fused-six-membered-ring)
- [折叠八元碳环](#rule-folded-eight-carbon-rings)
- [环间与环外的多重键](#rule-multiple-bonds-between-and-outside-rings)
- [扭转的环间 C=C](#rule-twisted-inter-ring-c-c)
- [弯曲烯酮](#rule-bent-ketenes)
- [烷氧基氧鎓与还原态](#rule-alkoxy-oxonium-and-reduced-alternatives)

</details>

<details markdown="1">
<summary>补充局部几何约束</summary>

- [三碳片段与吡咯环连接键](#rule-three-carbon-fragments-and-links-between-pyrrole-rings)
- [长而弯曲的 C≡N⁺](#rule-long-bent-c-n)

</details>

<details markdown="1">
<summary>金属候选评分</summary>

- [同一金属组合内如何选配体](#rule-which-ligand-is-kept-for-one-metal-combination)
- [芳香环和芳香原子的计数](#rule-counting-aromatic-atoms-and-rings)
- [共轭原子、共轭键与局部平面](#rule-conjugated-atoms-bonds-and-local-planes)
- [电荷与自由基局域化](#rule-charge-and-radical-localization)
- [内圈半径与可见性](#rule-inner-sphere-radius-and-visibility)
- [内圈的双自由基](#rule-visible-inner-sphere-diradicals)
- [相邻的同号电荷](#rule-adjacent-charges-of-the-same-sign)
- [配位原子与金属同号](#rule-when-donor-and-metal-have-the-same-charge-sign)
- [零价金属与有机阳离子](#rule-zero-valent-metals-and-an-organic-cation)
- [零价金属下的共振补偿路径](#rule-resonance-compensation-with-zero-valent-metals)
- [欠饱和的有机阳离子](#rule-unsaturated-organic-cations)
- [负价金属的电荷平衡](#rule-balancing-a-negative-metal)
- [重复配体的电荷对称性](#rule-charge-symmetry-of-repeated-ligands)
- [多齿碳环中的 π 键中断](#rule-interrupted-pi-bonding-in-a-multidentate-carbon-ring)
- [配位构型与金属高价态](#rule-high-metal-valence-and-coordination-geometry)
- [短 C–O 与长 O–O](#rule-short-c-o-and-long-o-o)
- [长羰基及适用范围](#rule-elongated-carbonyls)
- [自由基清理后如何校验 N=N 和 N=O](#rule-checking-n-n-and-n-o-after-radical-cleanup)
- [环内累积双键的角度与金属配位](#rule-cyclic-cumulene-angles-and-metal-coordination)
- [紧凑平面含氮六元环](#rule-compact-planar-six-membered-nitrogen-rings)
- [结构失谐分包含哪些项](#rule-what-enters-structural-discordance)
- [按首轮配体电子分配固定电荷局域化参照](#rule-reference-groups-for-spin-and-two-electron-centers)
- [电荷局域化容差](#rule-charge-localization-tolerance)
- [拓扑、几何、UFF 与平局处理](#rule-topology-geometry-uff-and-ties)

</details>

<details markdown="1">
<summary>配位恢复</summary>

- [σ 供体的方向](#rule-sigma-donor-directions)
- [弯折供体与羰基氧的孤对方向](#rule-lone-pair-directions-on-bent-donors-and-carbonyl-oxygen)
- [桥联阴离子与配位距离](#rule-bridging-anions-and-coordination-distances)
- [补 π 配位键的距离与夹角](#rule-distance-and-angle-checks-for-pi-coordination)
- [自由基和未解析双电子中心](#rule-radicals-and-unresolved-two-electron-centers)

</details>

## 由金属态确定配体的重建目标 {#金属搜索与选择}

### 金属态枚举

配体的目标电荷 **q** 等于体系总电荷减去各金属形式电荷之和。未配对电子目标 **r** 等于多重度减一，再减去各金属的未配对电子数。如果 r 小于零，就跳过这组金属态。

以快速开始中的钌配合物 JEGLOA（中性、单重态）为例，若钌取 +2 且没有未配对电子，配体合计就必须带 −2，未配对电子目标为零。重建结果中，两个氯各承担 −1。[查看 JEGLOA 的结构对照](../../README.zh-CN.md#快速开始)

<details class="rule" markdown="1">
<summary id="rule-where-do-candidate-metal-states-come-from">金属价态从哪里来</summary>

Open Babel 先从 XYZ 中识别金属原子。对每个金属，MolGR 从元素表中取出优先尝试的价态和备选价态，再用周围的配位原子估计每种价态下可能有几个未配对电子。一个价态配上一个未配对电子数，就是这个金属的一种候选状态。

重建配体时，MolGR 暂时从成键图中移出金属，但保留金属的元素、编号和坐标。因此，即使两个候选共用一张配体图，后续仍能逐一比较金属的位置和电子分配。

</details>

<details class="rule" markdown="1">
<summary id="rule-how-does-the-ligand-field-constrain-spin">配体场怎样限定自旋分支</summary>

同一种金属价态可能有几种电子排布。电子较多地成对时，未配对电子较少，称为**低自旋**；未配对电子较多时称为**高自旋**。周围配体对这种排布的影响称为**配体场**。

MolGR 先根据元素和候选价态估算各电子壳层的占据。对过渡金属，剩余的 s、p 电子可计入 d 壳层，直到其达到 10 个电子。随后用共价半径和配位距离上限筛出可能向金属提供电子的原子（**供体**）。模型把卤素视为弱场，氧、硫为弱至中等场，氮为中等场，中性膦和碳供体为强场，再按距离和配位构型修正评分。

| 评分落点 | 保留哪些电子排布 |
| --- | --- |
| 低于弱场阈值减去模糊区宽度 | 只试高自旋端 |
| 高于强场阈值加上模糊区宽度 | 只试低自旋端 |
| 在两者之间，含边界 | 两端都试，较接近的一端优先 |

这两个阈值分别由 `weak_field_threshold` 和 `strong_field_threshold` 设置，`field_ambiguity_margin` 控制判定留出的余量。平面四方配位、d 壳层有 7、8 或 9 个电子的金属，另按该构型的低自旋规则处理。

</details>

<details class="rule" markdown="1">
<summary id="rule-how-is-the-spin-budget-shared">金属和配体怎样分配自旋预算</summary>

在 MolGR 中，**自旋预算**指整张图允许分配的未配对电子数，取输入多重度减一。例如三重态的预算为 2：若金属中心合计占用 1 个，配体就须保留 1 个。若金属已经占用 3 个，该组合立即跳过。

单重态的预算为零，因此模型只尝试所有金属和配体都分到零个未配对电子的组合。两个局域自由基也可能通过自旋耦合形成真实的单重态；要识别这种情况，还需要独立的电子结构或实验证据。

</details>

### 搜索空间压缩

假设一个中性双金属体系处于单重态，且两个金属位点都没有未配对电子。在同一搜索层内，下面两组分配对配体提出完全相同的要求。只需重建一次配体，随后仍要分别检查两种金属态与配体是否相容。

<figure markdown="1">

[![双金属电荷分配算例。两个位点分别取 +1、+2 或 +2、+1，都需要配体净电荷 −3 和零个未配对电子。](../assets/search-rules/charge-bucket.svg)](../assets/search-rules/charge-bucket.svg)

</figure>

<details class="rule" markdown="1">
<summary id="rule-when-can-metal-combinations-share-a-ligand-search">多金属组合剪枝、分层和共享配体的条件</summary>

**剪枝**就是提前跳过已经不可能满足输入的组合。多金属体系还用三种办法控制尝试次数。

1. 同一种金属的原子数超过阈值时，优先尝试这些原子具有相同价态和未配对电子数的方案。
2. 对有未配对电子的多金属体系，把价态组合按优先级分层。先试优先级高的一层，整层都找不到可评分的配对才进入下一层。
3. 把金属分成两半，分别列出每半可达到的分配，再拼接能满足总预算的两半。这样可以提前跳过不相容的组合。

同一层内，只要剩给配体的电荷 q 和未配对电子数 r 都相同，就把这些金属组合放在同一组，共用一次配体重建。

</details>

## 无金属准备、种子枚举与恢复层

每组配体坐标、目标电荷 q 和目标未配对电子数 r，都对应一次有机部分重建。这里的“无金属”指暂时移除金属后的键图，金属的元素和坐标仍可用于判断配位。搜索从一张暂定键级和电荷的图出发，这张起始图称为**种子**。

### 为什么要区分金属的内圈和外圈？

重建配体时，金属–配体键还没有确定。此时若用“哪个原子已经与金属成键”来分配配体电荷，就得先知道正在求的答案。只选离金属最近的原子也有问题：即使所有原子都离得很远，总有一个排第一。

MolGR 用距离先圈出**可能直接配位**的原子。对每个金属，落在该金属与配体原子这对元素的距离阈值内，称为**内圈**；超过阈值则在**外圈**。随后再看两者之间是否有其他原子遮挡。足够近且路径通畅，才叫**内圈可见**。这给配体重建提供了一条局部线索；最终是否补配位键，还要检查供体的电子状态和方向。

### 两个氧都能带负电，选哪一个？

甲酸根的两条 C–O 键都长 1.25 Å，仅凭键长很难决定把负电荷画在哪个氧上。在下面两次重建中，甲酸根的坐标完全相同，只有钠的位置改变。两氧的化学条件并列时，MolGR 把单键和负电荷分给靠近钠的氧。

<figure markdown="1">

[![钠在上方时，上方氧得到单键和负电荷；钠移到下方后，单键和负电荷随之换到下方氧。](../assets/search-rules/formate.svg)](../assets/search-rules/formate.svg)

</figure>

如果钠离两个氧都很远，两氧都在外圈，略微靠近钠也没有优先权。两条 C–O 键的长度若已明显不同，则保留原来的键级判断。图中关闭了配位键补全，以便直接观察配体内部的变化。[甲酸根对照测试](../../tests/test_coordinated_anion.py)

<details class="rule" markdown="1">
<summary id="rule-how-is-the-initial-metal-free-graph-prepared">无金属图的初始建键顺序</summary>

1. 检查从坐标感知到的初始键，删去过长的连接，再根据距离和可用价态补键（`make_connections`）。
2. 整理容易被误判的局部键级（`pre_clean`）。例如，孤立 CO 的初始单双键画法会先统一，后面再分配电荷。
3. 为当前键图推断初始形式电荷和未配对电子（`fresh_omol_charge_radical_initial`）。
4. 用目标电荷减去当前所有原子的形式电荷之和，得到**剩余电荷预算**。例如目标为 −2、图上已有 −1，就还要分配 −1。随后每调整一处键级或电子分配，都据此更新剩余量。

[Python 实现](../../src/molgr/fallback/utils/no_metals/preparation.py) · [C++ 实现](../../src/cpp/src/utils/no_metals/preparation.cpp)

</details>

<details class="rule" markdown="1">
<summary id="rule-when-can-the-carboxylate-oxygens-exchange-assignments">两个氧何时可以交换单键和负电荷</summary>

先按局部成键模式（用 SMARTS 这种子结构查询写法描述）、剩余电荷和元素决定哪些原子优先带负电。只有这些条件都打平时，才比较到金属的距离。同一目标组内，每个原子到最近内圈可见金属的距离只算一次，取整到 0.001 Å。距离相等或两者均无内圈接触时沿用原子顺序。
正电中心的邻位补偿仍先比较电负性，环戊二烯基负离子规则在已有的合格匹配间使用同一距离判据。
正电荷分配沿用原规则。

初始键图可能把羧酸根的任一个氧画成双键氧。在已有的羧基负电荷分配步骤中，若两个氧均为
无氢末端，三配位中性碳的第三个邻居为 C 或 H，两条 C–O 键均在 1.20–1.34 Å 且相差至多
0.03 Å，则可将单键和 O⁻ 一起分给更靠近金属的氧。该选择消费原来的一份自由基和电荷预算，
沿用既有的种子、搜索与验证流程。

**例**　上图中两条 C–O 都是 1.25 Å，靠近 Na⁺ 的氧带负电。只把远端 C–O 拉长到 1.32 Å，两条键就相差 0.07 Å，超过 0.03 Å 的上限。此时保留近端 C=O、远端 C–O⁻。

</details>

### 什么时候要多试一种起始结构？

四配位磷的两个轴向键若接近一条直线，另外两根键分布在侧面，就可能形成跷跷板构型。满足下列键长和键角条件时，MolGR 会同时尝试 P⁻ 和常规起始结构，再用电荷和自旋约束检验两者。图中以 BUBNUK 为例，右侧放大了一个磷和它相连的两个氧、两个氮。

<figure markdown="1">

[![BUBNUK 的完整分子和四配位磷的局部放大。两轴向氧接近共线，本例最终选中 P⁻。](../assets/search-rules/phosphoranide.svg)](../assets/search-rules/phosphoranide.svg)

</figure>

保持输入的总电荷和单重态，两个后端都选中 Pd 的形式电荷为 +2、这个磷为 −1 的结构。[BUBNUK 回归测试](../../tests/test_cpp_python_metal_candidate_parity.py)

<details class="rule" markdown="1">
<summary id="rule-when-does-preparation-retain-another-seed">何时保留额外种子</summary>

若坐标也支持另一种起始画法（如图中的 P⁻），MolGR 保留两张起始图，各自继续尝试。

两张图的目标电荷和自旋相同，但起点已经分出去的电荷可能不同，剩余预算要分别计算。若种子指定某处的键级或电子状态，后续校验还要核对该处。最后把各个种子找到的有效配体交给金属态评分。[配位种子生成规则](../../src/molgr/fallback/utils/coordination_seeds.py)

</details>

<details class="rule" markdown="1">
<summary id="rule-four-coordinate-phosphorus-and-the-seed-limit">四配位磷的键角、键长与种子数上限</summary>

磷中心以四根单键连接 C/F 或 O/N 时，先检查这四根键的空间排列。两根近乎相对的键称为轴向键，另外两根是赤道向键。若符合跷跷板构型，就额外尝试 P⁻。C/F 类要求两个轴向 F，P–F 长度
1.45–1.85 Å、P–C 长度 1.60–2.05 Å；O/N 类要求两个轴向 O，P–O／P–N 长度
1.55–1.90 Å。两类都要求轴向夹角大于 165°、轴向／赤道向夹角 75–105°、赤道向夹角
80–140°。几何不明确或退化时不开放该附加分支。每次 P⁺→P⁻ 都使剩余电荷预算增加 2，
随后经过原有电荷／自旋校验和候选选择。原假设始终保留，多个局部变换的组合限制为
256 个种子。两个后端在电子刷新时均保留符合条件的 P⁻ 状态，不修改评分权重，也不直接
指定金属氧化态。

</details>

<details class="rule" markdown="1">
<summary id="rule-structural-evidence-for-bubnuk">BUBNUK 的结构证据</summary>

已有结构研究将同类配体组合表征为 Pd(II) 磷烷负离子／亚磷酰胺配合物，为四配位磷可带负电提供了实验依据。对新的输入，仍需比较符合其几何、电荷和自旋约束的候选。[原始报道](https://doi.org/10.1016/j.ica.2019.119239)

</details>

<details class="rule" markdown="1">
<summary id="rule-electronic-occupation-of-two-coordinate-silicon">二配位硅的电子占据</summary>

中性硅只连接两个邻居时，MolGR 可以先把两个电子留在这个原子上，暂缓决定它们如何排列。这就是**待解析双电子中心**。校验时根据目标未配对电子数，选择两个电子成对的单重态，或两个电子都未配对的三重态。

和二配位碳一样，硅还可以接受邻近杂原子提供的电子，形成 Si⁻–N⁺ 这样的电荷分离式。后续共振搜索、评分和补配位键都沿用选出的电子分配。

</details>

<details class="rule" markdown="1">
<summary id="rule-initial-bond-order-of-isolated-co-and-cs">孤立 CO / CS 的初始键级</summary>

对于无金属图中孤立、中性的 CO 和 CS，`pre_clean` 将单、双、三键种子统一为 C=X
准备态，再由电子推断和现有杂原子供电子规则生成 C⁻≡X⁺（X = O、S）。该规则要求两端
原子都只有对方这一个邻居，带取代基的羰基和硫羰基沿用原准备流程。杂原子供电子前还必须满足
“最外层电子数 − 形式电荷 − 总键价 ≥ 2”，确认确有可供出的孤对电子。因此，中性五键 P
不会因虚构孤对电子而增加为六价 P⁺。

</details>

<details class="rule" markdown="1">
<summary id="rule-when-does-a-three-carbon-fragment-admit-a-reduced-branch">三碳片段开启还原分支的条件</summary>

同一扩展阶段还允许非环状、三个碳均为二配位的局部片段探索还原分支：两条 C–C 键长须
均为 1.35–1.50 Å，差值不超过 0.05 Å，三个局部键角均为 110–150°。相邻碳是只连两根单键的卡宾中心，C=C 两端各有一个未成对电子，剩余负电荷预算至少为 2。附加的
C⁻=C⁻ 种子消费这两个负电荷，同时保留原有闭键种子。

金属选择阶段仅在三个碳同时对同一金属可见时，豁免该还原态的相邻碳负电荷冲突。
只有同一位点存在通过校验的还原候选，才把竞争的局域炔／卡宾形式计为几何冲突。
同一原子对只计一次，重复标注会先恢复上一轮调整。环内炔和以两个相邻碳同时配位的独立炔配体（η²-炔）沿用原选择行为，
电荷局域化容差与其他评分权重保持不变。

</details>

### 为什么从最少的电荷分离开始？

相邻两个原子各有一个未配对电子时，提高键级就可能让电子配对。MolGR 先搜索这种画法。如果这一层没有有效候选，再尝试把电子分到同一端。下图只画一对相邻位点。

<figure markdown="1">

[![第零层尝试将 A–B 改为双键；第一层允许一次电荷分离，分别尝试把负电荷放在 A 或 B。](../assets/search-rules/radical-pair.svg)](../assets/search-rules/radical-pair.svg)

</figure>

<details class="rule" markdown="1">
<summary id="rule-combining-choices-for-adjacent-radicals">相邻自由基如何组合动作</summary>

两个相邻原子各有一个未配对电子时，可以让这两个电子成键，把原来的单键升为双键；也可以把电子移到同一端，得到一正一负两个位点。多个相邻原子对可以各用不同的处理方式，即使它们共用一个原子，也会按顺序尝试可行的组合。

</details>

<details class="rule" markdown="1">
<summary id="rule-when-does-an-unclosed-n-o-seed-survive">为什么保留 N/O 的未闭合种子</summary>

当单键相连的 N 和 O 各有一个未配对电子、O 是不带氢的末端、N 还连着其他重原子时，若马上配成 N=O，就可能错过合理的肟酸根结构。因此，第 0 层除了尝试提高键级，还保留这张 N–O 单键图，让它也接受电荷、自旋和几何检查。

这里的层数按**电荷分离动作数**划分。第 0 层用零次，第 1 层恰用一次，依次类推。每层保留各个起点，也加入卡宾位点的未配对电子迁移后产生的新画法；重复的只留一份。第一次从整张图推断电子标记后，每个动作只更新受影响的原子。

</details>

<details class="rule" markdown="1">
<summary id="rule-where-does-an-individual-seed-stop">一个种子在哪一层停止</summary>

同一个种子的各层共用一份搜索记录。若两条路径抵达相同的电子分配，已经处理过的结构只需整理一次。判断还要不要沿新路径继续走时，MolGR 同时比较已走的步数和累计的分支偏差。找到有效候选的第一层会交出该层的全部结果，其他种子继续各自的搜索。

</details>

## 共振恢复策略

每个初始结构（种子）单独搜索。下图中，甲在主搜索就找到候选，乙要加深搜索才找到。两者都保留首次成功阶段的全部有效候选，所以甲先成功不会让乙失去比较机会。

<figure markdown="1">

[![两个种子分别在主搜索和加深搜索首次成功，各自跳过后续重试。](../assets/search-rules/recovery.svg)](../assets/search-rules/recovery.svg)

</figure>

只有前面各层都为空，才按配置加深、放宽遍历。仍无结果时，先尝试恢复畸变的 π 键（T1），最后才尝试断键（T2）。[搜索停止条件测试](../../tests/test_recovery_search_budget.py)

### 共振遍历顺序与去重

以烯丙基自由基为例，`·CH₂–CH=CH₂ ↔ CH₂=CH–CH₂·`。圆点代表一个未配对电子。从左式换到右式，原子位置不变，双键和圆点换了位置。这算一步**共振迁移**。从一个起始结构出发，依次尝试这样的迁移，就是这里所说的**遍历**。

<details class="rule" markdown="1">
<summary id="rule-which-move-is-tried-first">有几条路可走时，先试哪条？</summary>

默认设置 `uff_lite_gain` 会给每种迁移估分：改变键级后，局部键长和键角是否更合适？未配对电子的位置和共轭范围怎样变化？预估改善越大，越先尝试。Python 和 C++ 都按原子编号累加几何评分，避免近乎并列的分支因求和顺序不同而换位。

选择 `input_order` 时，则按程序列出迁移的顺序尝试，省去这一步估分。

</details>

<details class="rule" markdown="1">
<summary id="rule-what-do-depth-and-discrepancy-allow">“加深”和“放宽”各允许多试什么？</summary>

**深度**是一条路径可以连续走几步。**偏差**记录这条路径偏离首选分支的程度：每一步选排第一的方向加 0，选第二加 1，选第三加 2，沿途累加。例如，预算为 1 时，可以先选第二、再选第一（1 + 0），不能连续两步都选第二（1 + 1）。

主搜索最多走两步，偏差预算最多为 1，用户设定更小时取更小值。各层都无解才重试。先按配置加深，让一条路径走得更远，仍无解再放宽偏差预算，让排名靠后的方向也有机会。最后才尝试恢复畸变 π 键（T1）和断键（T2）。每次重试重新记录访问过的状态。[分支预算的回归测试](../../tests/test_recovery_search_budget.py)

</details>

<details class="rule" markdown="1">
<summary id="rule-why-deduplicate-twice">为什么要在整理结构前后各去重一次？</summary>

1. **整理前**，两条路径可能走到完全相同的电子分配。MolGR 按原子编号记录形式电荷、未配对电子、孤对电子等标记，以及各条键的键级。这份记录就是“状态键”。状态键和剩余电荷都相同的结构，只整理一次。程序用一张键索引表按两端的原子编号找到发生变化的键，更新这份记录。
2. **整理后**，不同的起点也可能得到同一张图。例如，`process_resonance` 可以把相邻的未配对电子配成键。如果整理后的状态键和剩余电荷相同，就只送一份去校验。`validate_omol` 再检查候选是否符合目标电荷、未配对电子数和局部成键条件。

</details>

<details class="rule" markdown="1">
<summary id="rule-how-are-metal-free-candidates-ranked">无金属候选的五级排序</summary>

多张配体图都满足输入时，按下列顺序逐项比较，前一项打平才看后一项。

1. 先比特定吡啶鎓类环的几何冲突数，再比各原子形式电荷的绝对值之和，接着比过长的羰基多重键数。这三项都取较小值。例如，+1 和 −1 虽然合计为零，绝对值之和仍是 2。
2. 比芳香原子数、芳香环数及芳香稳定性评分，依次取较高者。
3. 看 π 电子可以沿多少相连的原子和键离域，同时扣除电荷分布带来的罚分。这就是此处的共轭拓扑评分，依次比较扣分后的最大连续共轭区域、共轭原子数和共轭键数。
4. 优先保留多余自由基标记较少的图，再比较超共轭贡献，即相邻 σ 键的电子参与离域的程度。
5. 最后比较通用力场（UFF）对给定坐标上的有机骨架所打的分，取较低者。完全打平时，按原子编号记录的结构信息确定顺序。

</details>

## 局部几何与恢复条件

**终态**是搜索准备交付的完整键图。局部几何可以排除某种终态，同时允许搜索继续修改同样画法的中间结构。下面两图中的 O=N⁺=O 都是闭壳层，所有电子都已配对。两个末端氧到氮的距离都固定为 1.23 Å，只改变 O–N–O 夹角。

<figure markdown="1">

[![相同的 O=N⁺=O 分配弯曲到 125° 时被排除，伸直到 180° 时通过这项局部检查。](../assets/search-rules/nitronium.svg)](../assets/search-rules/nitronium.svg)

</figure>

125° 的候选不能作为最终答案，但搜索仍可从它出发改变键级。180° 的候选可以继续参与选择。亚硝酸根的电荷和键级不同，这条检查对它不适用。[不同角度与电子态的对照测试](../../tests/test_fallback_validate_omol.py)

<details class="rule" markdown="1">
<summary id="rule-where-does-geometry-enter-the-search">几何判据在准备、终态校验和有效候选比较中的作用</summary>

局部几何在以下步骤参与重建。

| 职责 | 对搜索的影响 | 已实现的例子 |
| --- | --- | --- |
| 分配负电荷 | 在化学判据并列的位点中选取一个，无需扩展搜索 | 优先选距可见内圈金属更近的原子 |
| 开启电子态假设 | 增加分支，同时保留常规种子 | C/F 或 O/N 四配位 P 的跷跷板排列 |
| 排除最终分配 | 冲突候选不能终止恢复，但中间态仍可继续变换 | 弯曲且电子分配已完成的 O=N⁺=O |
| 比较有效候选 | 存在兼容的替代候选时，才优先选择几何支持的分配 | 折叠 C8 环片段和平面大环 |

几何识别使用坐标、元素身份和显式邻居。候选键级与电子标签另行检查是否满足
规则的适用范围，不通过候选键级推断的杂化类型反过来证明几何结构。
未识别出某个模式本身不构成排除理由。配体局部规则在移除金属后工作；
涉及配位接触的规则使用金属流程显式传入的元素与坐标。
新增分支仍须满足原始总电荷与自旋约束。

后文的“位点外图一致”指被比较片段之外的原子标签、键，以及连接片段内外的键都符合该规则的匹配要求。有些规则允许先在副本上把同一结构的不同共振画法对齐。“独立冲突”指这次比较之外已经发现的其他结构问题。诊断字段记录哪条规则触发以及计数，方便回查评分原因。

</details>

<details class="rule" markdown="1">
<summary id="rule-phosphorus-centers">含磷位点</summary>

<details class="rule" markdown="1">
<summary id="rule-three-coordinate-r2p-s">三配位 R₂P–S</summary>

对于对金属可见的三配位 R2P–S 位点，可用 P 的锥形几何比较已有的 P⁺=S 与
P–S⁻ 候选。三个仅含配体邻居的键角须分别在 80°–130° 内，角度和在
300°–330° 内；S 必须为末端原子，两条 P–C 均为单键。只有存在电子分配已完成的
P–S⁻ 替代候选，且其金属形式电荷高二、金属与配体自旋预算和末端配位几何罚分相同、
独立冲突数不更高、局部外原子标签与键（包括跨边界键）相同时，才对 P⁺=S 增加
一个冲突。该比较不生成候选，也不取消对带正电供体的常规罚分。
诊断字段为 `metal_pyramidal_ps_geometry_conflict_count`。

</details>

<details class="rule" markdown="1">
<summary id="rule-cyclic-rpn2">环状 RPN₂</summary>

对应的环状 RPN2 比较仅覆盖对金属可见、带一个饱和碳邻居和两个环内氮邻居的
三配位 P。P–N 距离须为 1.64–1.85 Å，三个配体键角各在 80°–130° 内、总和在 300°–330° 内；发生变化的
N 只能连接两个 P。仅当完整的 P⁺=N 与 P–N⁻ 候选满足相同的位点外图、
自旋及金属电荷差约束时，才偏好保留 P 孤对电子的分配。
平面磷腈、开壳层及不存在兼容替代候选的情况不触发。具有 π 活性碳取代基的
位点也不触发，其耦合电子分配超出此局部规则范围。诊断字段为
`metal_pyramidal_pn_geometry_conflict_count`，供体惩罚权重保持不变。

</details>

<details class="rule" markdown="1">
<summary id="rule-pyramidal-p-c">三角锥形 P⁺=C</summary>

P⁺=C 终态同时接受键长与三角锥几何检查：P 不在环内，只有三个碳邻居且键级
总和为四，双键端碳为中性；P=C 严格介于 1.78–2.10 Å，每个 C–P–C 角严格
介于 80–130°，三角之和严格介于 300–330°。P 和双键端 C 均须为已解析的
闭壳层且无隐式氢。含环、杂原子取代和 C⁻=P⁺ 表示保留候选资格。该配体局部
检查不改变具有可用孤对电子的阳离子供体惩罚，也不指定金属氧化态。

</details>

</details>

<details class="rule" markdown="1">
<summary id="rule-aromatic-rings-and-conjugated-ligands">芳环及共轭配体</summary>

<details class="rule" markdown="1">
<summary id="rule-ortho-dioxygen-substituted-aryl-rings">邻位双氧取代芳环</summary>

邻位双氧取代六元碳环的候选比较要求：环平面二面角偏离不超过 15°，
C–C 距离为 1.35–1.45 Å、极差不超过 0.06 Å，两个 C–O 距离均为
1.32–1.45 Å。末端氧必须对同一金属可见；带取代基的氧可以位于配位范围外。
只有存在金属身份及金属／配体自旋相同、金属形式电荷高 2、独立结构评分
不更差，且局部之外原子及跨边界键完全相同的芳香候选时，才给醌式候选
增加 `metal_ortho_dioxygen_geometry_conflict_count`。短羰基、自由基、缺失几何
或缺少完整配对候选时不作此偏好。该规则是候选选择的局部几何依据，
不是通用 C–O 键长阈值，不改变输入多重度。

</details>

<details class="rule" markdown="1">
<summary id="rule-ortho-amido-and-n-heterocyclic-carbene-nhc-substituents">芳环上的氨基负离子与氮杂环卡宾（NHC）</summary>

邻位氨基负离子氮／NHC 取代芳环的对应比较要求两个芳基 C–N 距离均为
1.36–1.46 Å，六元碳环还须接近平面（二面角偏离不超过 15°），环内 C–C 为 1.35–1.45 Å，最长键与最短键相差不超过 0.06 Å。NHC 必须是电子分配已完成的
平面 N2C3 五元环，环内键长为 1.30–1.46 Å，具有 C=C 骨架以及位于两个
三配位氮之间的二配位 C⁻；允许正电荷位于任一氮上的 C⁻=N⁺ 贡献式。
氨基负离子氮和卡宾碳须对同一金属可见，连接芳环的 NHC 氮无需直接配位。
完整 NHC 环属于局部比较范围。仅当存在满足相同位点外图、金属电荷差 2、
自旋和独立评分约束的芳香／氨基负离子完整候选时，才给醌式候选增加
`metal_aryl_amido_nhc_geometry_conflict_count`。这项计数只影响已有候选的排序。阳离子供体仍按原规则评分。

</details>

<details class="rule" markdown="1">
<summary id="rule-amino-substituted-cyclopentadienyl-cp-and-indenyl-rings">氨基取代的环戊二烯基（Cp）与茚基</summary>

氨基取代 Cp／茚基候选采用独立的局部比较。平面 C5 环须整体对同一金属可见，
C–C 距离为 1.38–1.48 Å、极差不超过 0.06 Å。环外 C–N 距离为
1.36–1.46 Å；氮具有两个饱和碳取代基且接近平面，各键角为 100–140°、
角度和至少为 355°。允许稠合一个中性平面六元碳环，其 C–C 距离为
1.35–1.48 Å、极差不超过 0.10 Å；该环纳入局部范围，允许环上交替的单双键（凯库勒式）随电子分配变化。仅当存在金属形式电荷高 2、局部之外原子及跨边界键不变，
且自旋与独立结构评分兼容的“环负离子／中性氨基”完整候选时，才给
“中性环／亚胺鎓”候选增加 `metal_amino_c5_geometry_conflict_count`。
缺少几何、电子分配未完成、其他稠环体系或缺少完整配对候选时均不触发。

</details>

<details class="rule" markdown="1">
<summary id="rule-bis-ortho-phenoxy-formazans">含 N–N–C–N–N 骨架的双邻苯氧基配体（formazan）</summary>

对于双邻苯氧基 formazan 配体，候选集比较识别与两个不相交的平面 C6 环相连的
平面 N–N–C–N–N 骨架。要求 N–N 为 1.24–1.33 Å、中心 C–N 为 1.32–1.43 Å
（同类两条键的差均不超过 0.04 Å）、芳环 C–N 为 1.36–1.46 Å、末端 C–O 为
1.30–1.40 Å。环内 C–C 为 1.35–1.46 Å，极差不超过 0.06 Å，局部二面角偏离
平面小于 15°。局部原子不使用隐式氢，电子分配须为已完成的闭壳层状态。
两个外侧 N 和两个 O 须对同一金属可见。只有存在金属电荷高二的三负离子替代候选，
且金属／配体自旋预算、末端配位几何罚分相同，独立冲突数不更高，局部外原子标签及键
（包括跨边界键）完全一致时，才对单负离子的醌式分配计入一个冲突。
诊断字段为 `metal_formazan_geometry_conflict_count`。该比较不排除搜索中间态，
也不调整全局电荷局域化容差。
还原态 N–N–C–N–N 骨架按整体 −1 电荷和已完成的 C/N 价态识别，
同时接受 C⁻ 和 N⁻ 共振式。

</details>

<details class="rule" markdown="1">
<summary id="rule-quinodiimines">醌二亚胺</summary>

醌二亚胺比较识别平面 C6 环：C–C 为 1.35–1.45 Å、极差不超过 0.06 Å，
局部二面角偏离平面小于 15°；相邻两个环外二配位 N 的 C–N 为 1.36–1.46 Å，
且均对同一个金属可见。只有存在兼容的还原 C–N 候选，且每个改变的位点由金属
形式电荷增加 2 补偿时，才对 C=N 分配计入冲突。金属／配体自旋预算及末端配位几何罚分
必须相同，独立结构冲突不能增加。片段外原子及跨边界键必须一致；比较副本可沿
侧链交替单双键，把 C/N/O 阴离子端点的电荷转移到核心 N，但不能穿过其他核心
原子。路径限 32 个原子、4096 个搜索状态、32 个归一化变体；达到上限则放弃
该项偏好，不使用截断遍历的部分结果。实际候选图不变。诊断字段为
`metal_quinodiimine_geometry_conflict_count`。

</details>

<details class="rule" markdown="1">
<summary id="rule-terminal-polyenamines">末端多烯胺</summary>

多烯胺比较识别以显式 CH2 终止的完整非环状 N–C3/C5/C7/C9 链。三配位 N
须近似平面（键角和 >355°），C–N 为 1.30–1.43 Å，C–C 为 1.30–1.50 Å，
每对相邻 C–C 的长短差 >0.02 Å。链上键角为 105–145°，二面角偏离平面小于
15°。末端两个 C 须对同一个金属可见，N 不可见。反向键长分配的亚胺鎓候选，
只有在存在金属电荷高 2、N 中性且链中含一个还原 C 的有效替代候选时才计入
冲突。允许负电荷在链内迁移的共振表示；片段外原子、跨边界键、自旋预算和末端配位几何
罚分须一致，独立冲突不能增加。诊断字段为
`metal_polyenamine_geometry_conflict_count`。这两项比较均不排除搜索中间态。

</details>

</details>

<details class="rule" markdown="1">
<summary id="rule-oxygen-containing-fragments">含氧片段</summary>

<details class="rule" markdown="1">
<summary id="rule-c-o-multiple-bonds">C–O 多重键</summary>

候选验证排除两类限定的 C–O 模式：有取代基的碳与末端氧形成三键，且
1.20 < C–O < 1.60 Å、0° < R–C–O < 150°；以及连接二配位氧的 C=O，且
1.42 < C–O < 1.65 Å。孤立 CO、近线性的酰鎓及通常的末端羰基仍可参与选择。
几何冲突候选不能终止搜索，但中间态仍允许遍历，因为后续变换能够修正其键级。

</details>

<details class="rule" markdown="1">
<summary id="rule-c-n-o-and-c-n-o">C–N=O 与 C=N–O</summary>

另一个局部筛选针对 C–N=O：当 N 为二配位、O 为无氢的末端氧，且 N–O 为
1.30–1.50 Å、单键 C–N 为 1.20–1.34 Å 时，排除该键级候选，保留 C=N–O 的搜索机会。
氧通过单键连接四个单键的硼酸根封端时也适用这一筛选；其他氧取代形式不在扩展范围内。
对多中心配位碳环计算芳环还原失谐时，
含四配位碳的环不参与，因为其连续 π 系统已中断。

</details>

<details class="rule" markdown="1">
<summary id="rule-bent-o-n-o">弯曲的 O=N⁺=O</summary>

对于电子分配已完成的闭壳层 O=N⁺=O，若两个 O 均为末端氧、N 只有两个显式邻居、
两条 N–O 均为 1.05–1.40 Å，且 0° < O–N–O < 150°，则排除该最终候选。
亚硝酸根、有额外取代基、存在未配对或延迟电子标记、坐标缺失及两个氧位置重合时，
不应用此筛选。无金属阶段只使用配体坐标；被排除的候选不能终止恢复搜索，
但仍可作为中间态继续变换。

</details>

<details class="rule" markdown="1">
<summary id="rule-charge-compensation-in-n-c-s-s">N⁺–C(=S)–S⁻ 的电荷补偿</summary>

局部阳离子补偿还识别 N⁺–C(=S)–S⁻：三配位亚胺鎓 N 必须另有一条 C=N 键，
中心碳和两个末端硫均须为电子分配已完成的闭壳层。该限定路径不计入未补偿的
有机阳离子冲突；远端阴离子、饱和间隔基及有额外取代基的硫均不提供此豁免。

</details>

</details>

<details class="rule" markdown="1">
<summary id="rule-fragments-with-an-n-n-bond">含 N–N 键的片段</summary>

<details class="rule" markdown="1">
<summary id="rule-acyclic-c-n-n-c">链状 C–N=N–C</summary>

针对 C–N=N–C，另一个局部筛选要求两个 N 均只有两个显式邻居、无隐式氢，
N–N 不在共价环内、键长为 1.30–1.50 Å，且两侧 C–N 单键都为 1.20–1.35 Å。
环内 N–N 不参与该筛选，因为链状局部规则没有描述环内离域。只有同时满足这些
条件才排除 N=N 候选，保留 C=N–N=C 的搜索机会；不能仅凭 N–N 较长就排除
偶氮结构。该检查在解析延迟电子标记前执行，被拒绝的中间态仍可继续探索。

</details>

<details class="rule" markdown="1">
<summary id="rule-asymmetric-azo-thione-units">不对称偶氮／硫酮</summary>

不对称 C–N=N–C(=S) 另有一项限定检查：N/N/C/S 均须为电子分配已完成的中性
闭壳层，两个 N 均为二配位且各自连接碳；非环 N–N 为 1.30–1.50 Å，一侧单键
C–N 为 1.20–1.35 Å，末端 C=S 为 1.72–1.90 Å，含硫中心碳有三个显式邻居。
该条件排除几何冲突的偶氮／硫酮终态，使 N–N=C–S 分配仍可被探索。取代硫、
N–H、自由基／未解析电子状态及缺失几何不适用。

</details>

<details class="rule" markdown="1">
<summary id="rule-long-bent-c-n-n">长且弯曲的 C–N⁺≡N</summary>

已解析的 C–N⁺≡N 分配还须满足局部三键几何：当中性末端 N 只有一个配体邻居、
正电 N 有两个配体邻居，N–N 为 1.24–1.50 Å、C–N 单键为 1.15–1.60 Å 时，
小于 150° 的 C–N–N 夹角会排除这一长而弯曲的三键终态。两个 N 均须不在环内、
为闭壳层且无隐式氢。短键、接近线性的重氮鎓结构、环及未解析电子状态不受此
限制。检查只使用配体几何，不指定金属电荷，也不修改候选评分权重。

</details>

<details class="rule" markdown="1">
<summary id="rule-bent-c-n-n">弯曲的 C=N⁺=N</summary>

已解析、非环的 C=N⁺=N 分配也接受局部几何检查：外侧 N 为中性且有两个
配体邻居，或带负电且只有一个邻居；碳为中性且有三个邻居，C–N 为 1.15–1.50 Å，N–N 为
1.20–1.50 Å。小于 150° 的弯曲 C–N–N 夹角排除这一累积双键终态。
三个原子均须为闭壳层、无未解析电子标签且无隐式氢。接近线性的末端重氮
的结构及缺失几何不适用。两个后端的候选校验与拟议 π 键清理共用同一判据。

</details>

<details class="rule" markdown="1">
<summary id="rule-short-n-n-and-the-two-flanking-c-n-bonds">短 N–N 与两侧 C–N 键长</summary>

相应的短 N–N 检查在 N–N 为 1.20–1.31 Å、两端 C–N 均为 1.35–1.50 Å 时，
排除已解析、中性的 C=N–N=C 终态。两个 N 均不在环内且有两个显式邻居；
两个 C 均有三个邻居，除所检查的 N 外只连接 C/H。四个原子均须为闭壳层、
无未解析电子标签且无隐式氢。这组联合键长支持偶氮结构；formazan 等含额外
杂原子共轭支路的体系仍交由完整候选比较，不适用这一局部规则。检查不指定
金属氧化态。

</details>

</details>

<details class="rule" markdown="1">
<summary id="rule-how-are-proposed-n-n-and-n-o-electron-transfers-checked">拟议的 N–N / N–O 电子转移如何预检</summary>

正电荷分配也会先在临时图上执行拟议的 N–N/N–O 电子供给操作，再用最终校验的
同一判据检查其电荷、电子状态和键级。被拒绝的操作不消耗电荷或自由基预算，
程序继续尝试排序中的下一项，避免弯曲 O=N⁺=O 或 C=N⁺=N 操作使本可成立的
分配整体被淘汰。原始输入约束及通过几何检查的操作之间的优先级保持不变。

</details>

<details class="rule" markdown="1">
<summary id="rule-nitrogen-macrocycles-and-folded-carbon-rings">含氮大环与折叠碳环</summary>

<details class="rule" markdown="1">
<summary id="rule-phthalocyanine-metal-displacement-from-the-donor-plane">酞菁金属偏离供体平面</summary>

大环候选比较也识别酞菁等结构中的平面 C8N8 十六元交替环，并要求四个 C4N
五元环各与内环共享三个原子。只有这四个五元环上的 N 须同时可接近同一金属，
另外四个桥连 N 仍参与电子计数。对单金属候选，四个供体 N 中任取三个可定义一个平面。
若四个平面均能确定，且金属到每个平面的垂直距离均大于 0.80 Å，则跳过该内环的
16π／18π 冲突计数，让两种电荷分配继续参与其余评分。0.80 Å 是此环型的经验阈值。

</details>

<details class="rule" markdown="1">
<summary id="rule-comparing-4n-and-4n-2-tetrapyrrole-circuits">四吡咯大环的 4n / 4n+2 比较</summary>

这里的 4n 和 4n+2 按环中参与离域的 π 电子计数。例如 16 个属于 4n，18 个属于 4n+2；计数对象是配体内环。

四吡咯大环的几何识别要求存在 15／16 元 C/N 内环，四个二配位 N 各自属于
一个 C4N 五元环，且各五元环与内环共享三个原子。内环碳具有三个显式邻居，
全部原子无隐式氢；环内键长为 1.25–1.50 Å、键角为 60–170°，每个局部二面角
偏离平面小于 15°。该限定结构用于打开额外搜索分支，不是通用芳香性或价态判据。
对于电子分配已完成的闭壳层 C(电荷 0，价态和 4)／C(−1，3) 和
N(0，3)／N(−1，2)，内环模型按原子数减去环内形式电荷计算 π 电子数。
只有同一位点已有相差两个电子的有效 4n+2 候选、同一金属形式电荷补偿该差值时，
才对 4n 候选计入冲突。四个 N 必须对同一个金属可见，自由基预算、末端配位几何罚分
必须一致，独立结构冲突数不能增加。孤立候选、自由基或未解析电子状态不适用。
诊断字段为 `metal_macrocycle_electron_conflict_count`；这不是金属的通用 18 电子规则。

</details>

<details class="rule" markdown="1">
<summary id="rule-fifteen-membered-aza-circuits-with-a-fused-six-membered-ring">含六元环的 15 元含氮内环</summary>

同一候选比较还识别一类限定的含氮大环：平面的 15 元 C/N 内环与三个 C4N
五元环、一个 C4N2 六元环相连，每个小环与内环共享三个原子；内环键长须为 1.25–1.50 Å，键角为 60–170°，各局部二面角偏离平面小于 15°。内环 C 有三个显式邻居，N 有两个或三个，全部氢显式。
这些小环中的四个二配位 N 必须对同一金属可见，桥连 N 不必属于配位位点。
已解析的中性三配位 N 以 p 孤对电子贡献两个电子，其余允许的位点按一个电子
减去形式电荷计数。该扩展只比较已有候选。

</details>

<details class="rule" markdown="1">
<summary id="rule-folded-eight-carbon-rings">折叠八元碳环</summary>

折叠八元碳环使用独立的局部判据：四碳片段的三条键为 1.40–1.46 Å，极差不超过
0.03 Å，两侧连接键为 1.43–1.55 Å；相对的片段中，两条 1.30–1.40 Å 键由一条
1.40–1.50 Å 键隔开。四碳片段的局部二面角偏离平面小于 15°，两侧折叠二面角
偏离平面 25–75°，环内键角为 90–150°。环内每个 C 都有三个显式邻居、无隐式氢，
电子分配已完成且为闭壳层。四碳片段须对同一个金属可见。只有已经存在的
C⁻–C=C–C⁻ 候选具有相同的识别位点、相容的自旋预算和末端配位几何罚分及不增加的独立结构
冲突数时，才对对应中性 C=C–C=C 分配计入冲突。每个改变的片段须由同一金属
形式电荷增加 2 补偿，允许两个片段一起转移。诊断字段为
`metal_folded_ring_geometry_conflict_count`。这是局部电子分配偏好，不是整个 C8 环
的芳香性判定。配体完整排序键相同的候选，先比较已有金属结构冲突数，再按原子
编号打破平局，避免任意共振式顺序左右金属态选择。

不能仅凭环内键长接近相等，就排除醌式或还原环的电子分配。

</details>

</details>

<details class="rule" markdown="1">
<summary id="rule-multiple-bonds-between-and-outside-rings">环间与环外的多重键</summary>

<details class="rule" markdown="1">
<summary id="rule-twisted-inter-ring-c-c">扭转的环间 C=C</summary>

终态校验还排除连接两个环碳的长且强烈扭转的 C=C：连接键长须为
1.47–1.65 Å，四种邻居组合的二面角均偏离共面超过 45°；至少一端连接
平面 C6 环，其环键均为 1.35–1.45 Å、极差小于 0.06 Å，局部扭转偏离
共面小于 15°。两端碳须中性、闭壳层、电子标签已解析、各有三个显式碳邻居，
另两个邻居的夹角须在 90–150° 内。环内键、带电或开壳层中心及缺失几何
不适用。两个后端只排除不符的终态候选，不改变输入电荷或自旋约束。

</details>

<details class="rule" markdown="1">
<summary id="rule-bent-ketenes">弯曲烯酮</summary>

环上 O=C–C=C=O 的弯曲烯酮（C=C=O） 终态，只有在完整局部几何同时支持酚氧负离子／
酰基分配时才被排除：末端烯酮 C=O 为 1.15–1.35 Å、C=C 为 1.44–1.65 Å、
C–C–O 角为 90–150°，相邻环内 C–C 为 1.38–1.45 Å，邻位末端 C=O 为
1.30–1.42 Å。两个环碳均有三个显式邻居，五个模式原子均为已解析的中性闭壳层，
且无隐式氢。仅有弯曲几何不足以触发规则，其他与金属结合的烯酮 保留候选资格。
上述检查只限制终态，中间态仍可探索，最终形式电荷仍由电荷／自旋约束决定；
无金属流程不会自行推断金属坐标。

</details>

<details class="rule" markdown="1">
<summary id="rule-alkoxy-oxonium-and-reduced-alternatives">烷氧基氧鎓与还原态</summary>

候选选择还会比较烷氧基氧鎓 C=C–C=O⁺–R 与已有的还原态 C⁻–C=C–O–R。
三个碳必须均为非芳香、具有三个显式邻居、无自由基和隐式氢，并对同一个金属
可见。较长 C–C 为 1.44–1.55 Å，较短 C–C 为 1.30–1.43 Å，两者相差超过
0.04 Å；C–O 为 1.30–1.42 Å，R 为四配位碳。只有同位点存在有效替代候选，
金属电荷增加 2、自由基预算相容，且独立结构冲突数不更大时，才对键级与上述
几何相反的氧鎓候选计入冲突。芳香 Kekulé 键和亚胺鎓不参与此规则。重复标注前
恢复旧计数，并依据候选计数快照判断，保证重复调用及候选顺序不影响结果。
诊断字段为 `metal_alkoxy_allylic_geometry_conflict_count`。

</details>

</details>

## 补充局部几何约束

有些几何偏好必须成对比较。例如，看见长短交替的三碳片段后，还要找到同位点的还原候选，并确认金属电荷能补偿这两个电子，才能对竞争分配记入冲突。

<details class="rule" markdown="1">
<summary id="rule-three-carbon-fragments-and-links-between-pyrrole-rings">三碳片段与吡咯环连接键</summary>

`local_cc_geometry` 比较两类限定 C–C 位点的已有有效候选：紧凑平面吡咯环之间
1.47–1.58 Å 的连接键，以及非环三碳片段中相邻的 1.46–1.60 Å／1.28–1.40 Å
键对。后者还要求键长差大于 0.08 Å、夹角为 95–145°。
只有同一位点已有相容的还原配体候选，并由同一金属形式电荷增加 2 补偿时，
才计入几何冲突。两者的自由基预算、独立结构冲突及位点外分子图须相容。
比较副本可规范化独立 Cp 阴离子及中性交替六／八元碳环。对于三碳片段，若负电荷
离域到相连支链，只有完整的闭壳层交替键路径能够恢复局部标签，且位点外整图匹配，
才认可该配对。比较上限为 32 个变体、32 个路径原子及 4096 个搜索状态；超限时
不施加该偏好。这些操作不判定芳香性，也不改变候选图。诊断字段为
`metal_local_cc_redox_geometry_conflict_count`。

</details>

<details class="rule" markdown="1">
<summary id="rule-long-bent-c-n">长而弯曲的 C≡N⁺</summary>

最终校验还会排除一种长 C≡N⁺ 分配：两端均为非环原子、恰有两个显式邻居，
外侧邻居均为碳，1.26 < d(C,N) < 1.50 Å，且两端夹角均小于 150°。
末端腈、短键或线性位点、环、未解析中心、自由基和缺少几何的情况不适用。
该检查不直接分配电荷或金属态。默认 Zn 状态表保留 0、+1、+2，不再用 +4
满足其余候选无法解决的配体目标。排除这条分支可能显露输入或重建失败，
并不意味着剩余候选自动获得化学正确性认证。

</details>

## 金属候选评分

同一目标组中的每个有效配体都与组内各金属态配对评分。等当前金属搜索层的所有组评完，再选出最佳组合。整层都没有可评分的组合时，才尝试下一层金属态。

钼配合物 YEVWAX 有两组与金属配位的 O₂。两组 O–O 距离都约为 1.46 Å。如果候选仍将这样的长键画成 O=O，评分会记下一处几何冲突。最终选出的图将两组氧都画成单键，每个氧带 −1。

<figure markdown="1">

[![YEVWAX 的含氢完整图与两个过氧片段。两个 O–O 键均为单键，四个氧分别带 −1。](../assets/search-rules/peroxide.svg)](../assets/search-rules/peroxide.svg)

</figure>

这个判据只适用于限定范围内、对金属可见的独立 O₂ 组分。排序比较整套金属与配体分配，单凭一条 O–O 键长无法指定钼的价态。[过氧配体与金属电荷回归测试](../../tests/test_cpp_python_metal_candidate_parity.py)

<details class="rule" markdown="1">
<summary id="rule-which-ligand-is-kept-for-one-metal-combination">同一金属组合内如何选配体</summary>

含金属路径保留全部通过验证的配体候选，包括独立配体选优时排在后面的备选。
同一目标组内，每个配体都和每组金属态配对评分；每组金属态最后只保留一个配体。`combination_index` 是诊断中记录的金属组合编号。组合内先比较末端配位几何罚分、吡啶鎓类环几何、
形式电荷绝对值和及长羰基冲突。接着比较氧、硫等硫属元素的键级与实际几何是否冲突，再检查欠饱和阳离子（正电原子的局部电子数低于闭壳层目标），比较配体骨架的各项排序指标，再比较配体结构与金属态的冲突数，最后用原子编号和成键信息确定并列候选的顺序。
完成当前层的所有配对评分后才选出结果。

配对复用配体的有机骨架力场评分。

</details>

<details class="rule" markdown="1">
<summary id="rule-counting-aromatic-atoms-and-rings">芳香环和芳香原子的计数</summary>

- 芳香环先由 Open Babel 标记，共享键的环合并为稠合环系，再整体检查。如果环系唯一原子的形式电荷和绝对值大于等于 4，整个环系不计入芳香环或芳香原子数。
- 该过滤避免高度电荷分离的环仅因形式上满足 `4n+2` 电子数而被当成芳环。
- 芳香环数或稳定性的损失会写入诊断记录，供后续排序比较；它们不增加第一轮使用的结构冲突总分。

</details>

<details class="rule" markdown="1">
<summary id="rule-conjugated-atoms-bonds-and-local-planes">共轭原子、共轭键与局部平面</summary>

以 C=C–C=C 为例，若两段双键所在的平面几乎互相垂直，π 电子就难以沿四个碳连续离域。MolGR 用平面重叠程度决定该片段能获得多少共轭评分。

- 用各端邻键（包括连到显式氢的键）确定局部平面。取垂直于这些平面的方向，两两计算夹角的余弦平方再求平均。这样整体转动分子或颠倒垂直方向都不改变评分。可配置的 `conjugation_min_plane_overlap`
  默认为 0.5（两个严格平面环境下对应 45°）。这是几何评分启发式；缺失或共线
  坐标不提供平面约束。存在多个相邻 π 通道时逐一检查，不按键编号任取一个。
  三键保留两组相互正交的 π 通道，不用链外取代基给它指定唯一平面。
  三配位 C/N 端点若三条键夹角均在 80–125°、角度和小于 330°，则不获得
  三角平面 π 共轭奖励。该保护要求三个显式邻居及非退化坐标，不改写键级或指定金属价态。
- 碳负离子、碳正离子、碳自由基和卡宾通过单键参与 π 共轭时，同样检查两端局部平面。
  两端所有邻键（包括显式 H 和芳香键）参与平面计算；电子标签不能绕过重叠阈值或
  锥形端点检查。相邻三键保留两个 π 通道，缺失几何不提供约束。
- 已完成电子分配的中性 sp2 杂原子，即使搜索活跃孤对数为 0，也可通过完整 Lewis 孤对参与共轭；另行检查八隅体和电子数。
- 中性孤对跨单键参与共轭须满足局部平面重叠条件，使用配置中的归一化四面体体积容差。
- 与芳香原子相连的环外多重键计入共轭；正交累积双键仍按原有规则分开处理。

排序还比较分子中最大的一片连续共轭区域有多大。

</details>

<details class="rule" markdown="1">
<summary id="rule-charge-and-radical-localization">电荷与自由基局域化</summary>

**局域化**描述电荷或未配对电子集中在哪些原子上。两张图的总电荷相同，分布仍可能不同。例如，相邻的 C⁻–N⁺ 可以局部抵消，两个远隔数根键的电荷则要分别评估。

- 正负原子罚分只有在直接成键的带电原子组内才带相反符号相加；中性原子不能桥接大配体中的远距离电荷。
- 这样保留局部两性离子/共振电荷抵消，同时避免把远距离电荷错误视为同一个离域抵消单元。
- 已解析的闭壳层叶立德（相邻的 C⁻—N⁺ 电荷对）（两端键级总和分别为 3、4）即使 π 平面不对齐，
  也保留局部抵消，不额外计入电负性反转惩罚。自由基、未解析中心及隐式 H 不适用；
  原子自身罚分和几何共轭检查仍分别计算。

局域化评分也记录自由基罚分。

</details>

### 金属候选失谐结构特征

“失谐”记录候选图中哪些局部特征与当前金属态冲突。上图的长 O=O 会影响候选的排名。评分本身只做比较，电荷和键级由前面的搜索产生。

#### 金属附近的位点

<details class="rule" markdown="1">
<summary id="rule-inner-sphere-radius-and-visibility">内圈半径与可见性</summary>

先检查距离。内圈半径等于金属与配位原子共价半径之和乘以 `metal_access_radius_scale`（默认 1.0），再加 `metal_coordination_extra_tolerance_angstrom`（默认 0.75 Å）。

再检查金属到原子的路径是否受阻。遮挡半径为遮挡原子的共价半径乘以上述比例，再加 `metal_access_clearance_angstrom`。配位恢复沿用同一距离和遮挡判据。

**例**　设 Zn 与 N 相距 2.10 Å，落在默认内圈范围内。两者之间没有其他原子时，N 对 Zn 可见。在连线中点放一个 C，Zn 与 N 的距离仍是 2.10 Å，但 C 遮住了路径，这个 N 就不能作为可见配位原子。

</details>

<details class="rule" markdown="1">
<summary id="rule-visible-inner-sphere-diradicals">内圈的双自由基</summary>

内圈可见的双自由基位点会记为冲突。例如，把氧化物配体画成孤立中性双自由基氧，可能说明候选金属态给配体留下的电荷不合适。P、S、Cl、Br、I 的双自由基标记可能代表孤对电子，予以豁免。

</details>

<details class="rule" markdown="1">
<summary id="rule-adjacent-charges-of-the-same-sign">相邻的同号电荷</summary>

相邻原子都带负电或都带正电，只要一端位于外圈或不可见，就计为冲突。

两端都是碳离子时，即使都在内圈且可见，相邻碳或隔着一个双键共轭桥的同号碳仍计入。例如 C⁻–C=C–C⁻。若需比较配体与金属的电荷符号，使用最近金属的候选价态。

</details>

<details class="rule" markdown="1">
<summary id="rule-when-donor-and-metal-have-the-same-charge-sign">配位原子与金属同号</summary>

内圈可见原子与非零价金属同号，或零价金属旁有正电配位原子时，检查局部电荷。如果该原子与相邻非金属原子的形式电荷之和为零，计 0。

其余情况下，电子分配已确定、仍有一对未成键电子可用于配位的正电供体计 0.5，同号且没有这类孤对的离子计 1，中性供体计 0。

</details>

#### 体系电荷的平衡

<details class="rule" markdown="1">
<summary id="rule-zero-valent-metals-and-an-organic-cation">零价金属与有机阳离子</summary>

体系总电荷 ≤ 0、全部金属均为零价，且配体有未获补偿的阳离子时，整个候选计 1 次冲突。该项涵盖内圈和外圈。

相邻电荷抵消、特定末端配位几何可以豁免。若同一几何共轭片段净电荷为零、负电荷全部来自碳，也可豁免。饱和桥或正交 π 体系会中断该片段。

</details>

<details class="rule" markdown="1">
<summary id="rule-resonance-compensation-with-zero-valent-metals">零价金属下的共振补偿路径</summary>

只剩一个已解析且满足八隅体的 +1 阳离子时，可在候选副本上沿交替键路径，将正电荷移到与阴离子相邻的中性 N/O/P/S 供体。中间原子限中性四价碳，路径上不能有隐式氢、自由基或未解析中心。

变换后须通过整图补偿检查。最多考察 32 条路径、每条 32 个原子和 4096 个状态。超限时保留惩罚，原图、电荷和自旋预算不变。

</details>

<details class="rule" markdown="1">
<summary id="rule-unsaturated-organic-cations">欠饱和的有机阳离子</summary>

正电非金属原子的局部电子数为“外层电子数 − 形式电荷 + 总键级”。低于闭壳层目标（H 为 2，其余为 8）且未获豁免时，金属候选计 1 次冲突。按键级计数可区分一个三键和一个单键。芳香阳离子和局部电荷已抵消的阳离子豁免。

</details>

<details class="rule" markdown="1">
<summary id="rule-balancing-a-negative-metal">负价金属的电荷平衡</summary>

每个负价金属默认计 0.5 分。有另一个正价金属，或存在位于所有金属内圈之外的 H⁺ 时，可豁免。其他外圈有机阳离子不能替代这两种补偿。

</details>

#### 配体对称性与构型

<details class="rule" markdown="1">
<summary id="rule-charge-symmetry-of-repeated-ligands">重复配体的电荷对称性</summary>

把彼此断开的有机片段按元素和连接关系分组，分组时忽略键级和形式电荷。同组片段的净电荷有差异，该组计 1 次冲突。

**例**　两个彼此断开的 CH₃ 片段具有相同的连接关系。分别分到 −1 和 0 时，这一组记一次冲突；两个都分到 −1 时记零次。

</details>

<details class="rule" markdown="1">
<summary id="rule-interrupted-pi-bonding-in-a-multidentate-carbon-ring">多齿碳环中的 π 键中断</summary>

“多齿”指同一个配体可以通过多个原子接近同一金属。同一金属至少能看见五元或六元全碳环中的三个内圈碳时，检查环上的 π 键。保留完整芳香或 Kekulé 表示，包括六元环的三个交替双键和负五元碳环的两个非相邻双键。其他符合条件的环中，每个负电碳计 1 分。

</details>

<details class="rule" markdown="1">
<summary id="rule-high-metal-valence-and-coordination-geometry">配位构型与金属高价态</summary>

平面四方配位的 Pd/Pt 取 +4 或更高价态，或线性配位的 Ag/Au 取 +3 或更高价态，各记 1 次冲突。

</details>

#### 配体的局部成键

<details class="rule" markdown="1">
<summary id="rule-short-c-o-and-long-o-o">短 C–O 与长 O–O</summary>

- 两项氧键几何检查各按每条冲突键计 1 分：末端无氢 O 与 C 均带负电、以单键相连，
  且 1.10 < C–O <1.30 Å；独立无氢 O₂ 组分在 1.40–1.65 Å 仍具有多重键，
  且至少一个 O 对金属内层可见。短 C–O 检查排除 CO 和 CO₂；
  中间 O–O 键长、游离 O₂ 和带取代基的过氧化物不触发上述两项评分规则。
  这些是保守的候选选择窗口，不是氧化态的普适判据；其他排序条件沿用各自的阈值。
- 候选生成保留长键独立 O₂ 的相邻自由基，交由遵守电荷／自旋预算的归一化处理，
  避免提前只留下 O=O 或 O+/O−。中性目标仍可闭合为 O=O，负电荷和自旋目标决定
  过氧或超氧候选是否有效。
  恢复阶段先消除过度成键的 N/P 正电中心，再尝试降低中性多重键的键级，
  避免在前者已能补足电子缺口时继续拆开正常羰基。

</details>

<details class="rule" markdown="1">
<summary id="rule-elongated-carbonyls">长羰基及适用范围</summary>

- 长羰基规则单独覆盖 1.35–1.60 Å 的醛酮型 C–O：O 为无氢末端原子，
  C 的配位数（计入显式／隐式氢）为 3，其余取代基仅为以单键相连的 H/C。
  CO/CO₂、酰胺、酯以及酚氧／烯醇盐位点不在此范围。候选生成保留相邻 C/O 自由基，
  交由电荷／自旋约束归一化；在配体目标电荷和未配对电子数都相同的候选中，在形式电荷绝对值和之后、
  拓扑指标之前比较剩余 C=O 冲突数，避免合理的还原配体候选被超共轭偏好覆盖。
  金属评分仅在 C/O 同时对同一金属内层可见时，每条双键增加 1 个冲突。
  中间和短 C–O 不受此项惩罚。此距离窗口是图选择启发式，不是氧化态的普适判据。

- 已接受的表示约定保留 NHC 型卡宾的 C−=N+ 和还原态配位 CO₂；长羰基规则不针对这两类表示。

</details>

<details class="rule" markdown="1">
<summary id="rule-checking-n-n-and-n-o-after-radical-cleanup">自由基清理后如何校验 N=N 和 N=O</summary>

- 四原子和六原子自由基清理在副本上应用完整的耦合键级变化后，使用最终校验相同的
  局部几何判据检查拟生成的 N=N 和 N=O。涉及电荷迁移的归一化也同时应用拟议的
  端点电荷。若不满足判据，则保留原图及端点电子供后续电荷分配，避免将可行的
  腙／肟负离子路径提前消耗为最终校验会拒绝的结构；几何阈值和候选评分均不改变。

</details>

<details class="rule" markdown="1">
<summary id="rule-cyclic-cumulene-angles-and-metal-coordination">环内累积双键的角度与金属配位</summary>

- 环内成键与电荷迁移清理避免新生成夹角小于 150°、两条双键均在环内的 C=C=C。
  会形成这种结构的相邻自由基暂交电荷／自旋归一化处理；羰基负电荷迁移也不能制造这种结构。
  外层金属候选评分豁免通过现有内层距离与可见性检查的中性 C=C=C 中心：这些位点的去金属
  表示不应仅凭游离配体角度判据淘汰，此时也不要求最终配位键已生成。不过，如果同一原子
  在另一个候选中具有芳香性，或另一个候选在同一连通配体中保留了更多芳香原子，
  且该候选的其他结构冲突（不计环内角度冲突）不更多，
  则仍保留角度惩罚，避免优先选择破坏芳香性的累积双键表示。芳香性在副本上重新感知，
  避免沿用候选编辑前的旧标记。远离金属或被遮挡的中心
  也保留角度惩罚；含杂原子或带电的累积双键同样不豁免。候选生成阶段的保护与其他
  排序优先级不变。

</details>

<details class="rule" markdown="1">
<summary id="rule-compact-planar-six-membered-nitrogen-rings">紧凑平面含氮六元环</summary>

- 无金属图的排序在电荷分离之前增加限定的吡啶鎓类环几何冲突项：仅检查六元 C/N 环，
  含一个碳负离子、其余环原子电荷为零、两条环内双键，以及两条环键均为单键的中性三配位 N；
  每条环键必须在 1.25–1.44 Å，所有循环二面角偏离平面不超过 15°。
  这是紧凑平面环的候选偏好，不是对还原态含氮环的一般禁令。
  在同一几何范围内，正电荷分配优先选择能补全六元交替环的 N 孤对电子供给。
  金属选择键与电荷局域化容差不变。

</details>

#### 排序与平局处理

<details class="rule" markdown="1">
<summary id="rule-what-enters-structural-discordance">结构失谐分包含哪些项</summary>

- 每个配体与金属态组合的配对复用该配体的有机骨架力场分数。
- `metal_discordance_structural_count` 是结构失谐之和，包括负价金属的分数型惩罚。
- `metal_discordance_count` 与结构失谐总数相同；芳香性损失和金属价态列表归属均不包含在内。
- 先比较 `metal_discordance_count`，只保留失谐分最低的候选。

</details>

<details class="rule" markdown="1">
<summary id="rule-reference-groups-for-spin-and-two-electron-centers">按首轮配体电子分配固定电荷局域化参照</summary>

每幅首轮配体代表图进入两类组。两类组都要求配体的目标未成对电子数相同。第一类还要求单重态双电子中心数相同。第二类先从该中心数扣除金属可见的单重态卡宾，再要求余数、芳香原子数和芳香环数分别相同。

在匹配任一组的首轮代表中，依次取结构冲突较少、电荷局域化罚分较低、组合编号较小者。保存其罚分和各金属的形式电荷。后续配体图按自身所属组查用这份首轮记录，参照图离开候选池后继续有效。若后续图的两种分组在首轮都未出现，则沿用同一金属组合的首轮代表所用的参照。

</details>

<details class="rule" markdown="1">
<summary id="rule-charge-localization-tolerance">电荷局域化容差</summary>

先用候选的电荷分布罚分减去同类候选的基准罚分。这个差值表示当前画法多付出了多少代价。默认容差为 0.3：差值为 0.29 仍在范围内，达到 0.30 就标记为超出容差。若任一金属的候选价态与基准相差超过 2，则只要差值大于零，就标记为超出。

排序优先选容差内的候选。配置项为 `metal_scoring.charge_localization_selection_margin`。

</details>

<details class="rule" markdown="1">
<summary id="rule-topology-geometry-uff-and-ties">拓扑、几何、UFF 与平局处理</summary>

端位亚硝酰（NO）的几何罚分用于两次比较。同一金属电子分配下，先比较配体候选的 NO 罚分，较小者优先。跨金属电子分配比较时，先比结构冲突，再比 NO 罚分。两项都相同才比电荷局域化超容差标志。罚分较高的有效候选仍可出现在后续名次。

只有无氢、经 N 端与单个金属配位、且满足 1.00 Å < *d*(N–O) < 1.25 Å 和 ∠M–N–O > 160° 的 NO 位点才贡献罚分。以 N 和 O 的形式电荷之和为 *q*，每个位点贡献 *w* × ((*q* − 1)/2)²，*w* 由键长和键角决定。因此在同一合格位点，NO⁺、中性 NO 和 NO⁻ 的贡献分别为 0、*w*/4 和 *w*。

后续按固定顺序逐项比较。先看电荷罚分是否超出容差，再看共轭原子和键、芳香原子和环、芳香稳定性，接着看自由基局域化罚分和超共轭。这里的“缺口”表示某项指标距离参照值还差多少。若此前指标相同，先比较形式价态高于 +2 的锌中心数，优先取较少者，再用有机骨架的通用力场（UFF）评分区分仍然并列的图。若仍相同，则按金属组合的枚举编号选定结果。

诊断信息里的 `selection_key` 依次记录这些比较值，亚硝酰几何罚分和电荷超容差标志的索引分别为 1 和 2，枚举编号 `combination_index` 排在最后。[评分条件与完整排序键](../../src/molgr/fallback/utils/metals/scoring.py)

</details>

## 配位恢复

选定分子图后，MolGR 可根据坐标补上配体指向金属的配位键。配体若用一个原子的孤对电子给电子，模型检查其 σ 配位方向；若用多重键的 π 电子配位，则检查金属与键的两端是否都足够接近。图中的 Fe 离腈氮更近，但 Zn 正对 C≡N 键轴的外侧，与氮的给电子方向更吻合。后处理因此选中 Zn。

<figure markdown="1">

[![保留显式氢的 H–C≡N 与 Fe、Zn。几何坐标相同，补键后只有较远的轴向 Zn 收到 N 的配位键。](../assets/search-rules/nitrile.svg)](../assets/search-rules/nitrile.svg)

</figure>

[腈、亚胺与胺的给电子方向测试](../../tests/test_post_process_config.py)

<details class="rule" markdown="1">
<summary id="rule-sigma-donor-directions">σ 供体的方向</summary>

- σ 配位根据描述键级、电荷和孤对电子的路易斯结构、杂化类型及显式氢坐标判断。端位 sp 供体（如腈氮和 CO 的碳端）
  接受位于键轴外侧半球的金属。二配位亚胺氮和单重态卡宾取外角平分线，三角锥形的胺、膦和胂取
  背向三个取代基的一侧。亚砜的 S⁺ 在剩余价电子足以形成孤对时可以配位。
  中性吡咯型芳香氮的孤对参与芳香体系，仍可参与 π 配位。

</details>

<details class="rule" markdown="1">
<summary id="rule-lone-pair-directions-on-bent-donors-and-carbonyl-oxygen">弯折供体与羰基氧的孤对方向</summary>

- 对折线形 sp³ 氧及其较重同族供体（如硫醚），两个理想化孤对方向分居配体键平面两侧。
  与三角平面中心相连的羰基氧，其两个方向位于平面内，与 C=O 键向外的延长线各成 60°。
  接近同一方向的可见金属先比较方向吻合度，再比较距离。已有配位键优先占据相应方向。
  若多种指派并列，只补上所有并列方案共有的接触。

</details>

<details class="rule" markdown="1">
<summary id="rule-bridging-anions-and-coordination-distances">桥联阴离子与配位距离</summary>

- 同一阴离子可以同时与多个金属配位，这称为桥联。对阴离子，多个金属也可以位于同一给电子方向。末端烷氧负离子、硫醇盐或共价连接的卤素只有一根配体键，
  绕键轴的方位无法确定，只排除从取代基方向 60° 锥内接近的金属。游离卤离子没有配体键轴。
  硫羰基等较重的端位多键供体还可参与侧向接触，沿用距离和可见性判据。
  配位搜索按 `距离 - 半径缩放 × 配位原子半径` 排序，以共同的
  `半径缩放 × 金属半径 + 容差` 判断提前停止；现有距离阈值和遮挡参数不变。

**例**　Cl⁻ 位于 Fe²⁺ 和 Zn²⁺ 之间，离两者各 2.20 Å。两侧都无遮挡时，配位补全会保留 Fe–Cl 和 Zn–Cl 两处接触，这个 Cl⁻ 就是桥联配体。

</details>

<details class="rule" markdown="1">
<summary id="rule-distance-and-angle-checks-for-pi-coordination">补 π 配位键的距离与夹角</summary>

两端到金属的距离差在 `pi_dative_distance_difference_tolerance_angstrom` 内（默认 0.10 Å）才考虑补键。对于两侧供体已配位同一金属的“供体–X=Y–供体”，如果从 X=Y 中点指向金属的方向与两侧供体–X–Y 平面的夹角均 ≤ 30°，则跳过中间键。芳香连接键也适用。

**例**　在 S–C=C–S 中，两个 S 已与 Fe 配位。保持两条 Fe···C 距离相等，把 Fe 放在配体平面内，只保留两个 S 的配位。把 Fe 移到双键上方并保持原来的 Fe···C 距离，两端碳也可以参与配位。

</details>

<details class="rule" markdown="1">
<summary id="rule-radicals-and-unresolved-two-electron-centers">自由基和未解析双电子中心</summary>

补配位键要知道配体能提供哪些电子。若原子有未配对电子，或它的两个电子还没确定是否成对，就跳过常规的原子给电子和 π 配位补全。

若 C、N、Si 或 P 的两个电子已经确定成对（单重态），可以沿成对给电子的路径成键。对于已识别的卡拜（carbyne）中心，另有专门步骤消耗未配对电子并形成金属–碳三键。两个后端都先筛选供体，再处理 Al 等金属的电荷和键的表示。

</details>
