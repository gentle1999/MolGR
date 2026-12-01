# MolGR 算法架构

[原理](../README.zh-CN.md#explanation--原理) · [English](ALGORITHM_ARCHITECTURE.md)

MolGR 从 XYZ 坐标、总电荷和自旋多重度出发，重建一个 RDKit 分子。无金属分子可以直接重建。对于金属配合物，MolGR 先尝试不同的金属电子态，由此算出配体应承担的电荷和未配对电子数，再比较哪些金属态与配体结构最相符。

[![MolGR 完整架构图。a 展示整体流程，b 展开配体搜索，c 和 d 分别展开 b 中的初始结构准备与共振搜索。](ALGORITHM_ARCHITECTURE.svg)](ALGORITHM_ARCHITECTURE.svg)

[矢量 PDF](ALGORITHM_ARCHITECTURE.pdf) · [300 dpi PNG](ALGORITHM_ARCHITECTURE.png) · [可编辑 Draw.io](ALGORITHM_ARCHITECTURE.drawio)

## 架构总览

- **a · 金属态如何选。** 同一层内，如果不同金属态留给配体的电荷和未配对电子数 `(q, r)` 相同，就共用一次配体搜索。各金属态仍分别与配体候选配对评分，整层评完再选出最佳组合。[评分规则](search-rules.zh-CN.md#金属候选评分)
- **b · 搜索何时停。** 每个配体初始结构独立搜索，保留首个成功层的全部有效候选。各层都无解才沿红线重试。一个初始结构找到结果后，其他初始结构仍继续搜索。[重试顺序](search-rules.zh-CN.md#共振恢复策略)
- **c · b 中的琥珀色步骤。** 准备配体时仍用得到金属坐标。例如，羧酸根的两个氧同样适合带负电且满足几何条件时，优先把负电荷分给更靠近金属的氧。[配体准备规则](search-rules.zh-CN.md#无金属准备种子枚举与恢复层)
- **d · b 中的蓝色步骤。** MolGR 沿共轭键移动电子，尝试不同的键级和电荷分配。去重后，只有符合目标电荷、未配对电子数和局部成键几何的候选才进入排序。

[重建模型与适用范围](../explanation/reconstruction-model.zh-CN.md) · [搜索与排序规则](search-rules.zh-CN.md) · [后端验证](../development/backend-validation.zh-CN.md) · [制图源文件与生成步骤](../assets/README.zh-CN.md#基准测试与算法插图)
