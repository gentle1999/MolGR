# MolGR 算法架构

[原理](../README.zh-CN.md#explanation--原理) · [English](ALGORITHM_ARCHITECTURE.md)

MolGR 从 XYZ、总电荷和自旋多重度重建 RDKit 分子。含金属时，先枚举金属态，再按剩余电荷和未配对电子数重建配体。无金属时直接从图 b 开始。

[![MolGR 完整架构图。a 展示整体流程，b 展开配体搜索，c 和 d 分别展开 b 中的初始结构准备与共振搜索。](ALGORITHM_ARCHITECTURE.svg)](ALGORITHM_ARCHITECTURE.svg)

[矢量 PDF](ALGORITHM_ARCHITECTURE.pdf) · [300 dpi PNG](ALGORITHM_ARCHITECTURE.png) · [可编辑 Draw.io](ALGORITHM_ARCHITECTURE.drawio)

## 架构总览

- **a · 金属态评分**　同层内配体目标 `(q, r)` 相同的金属态共用一次配体搜索。每种金属态与配体候选分别评分，整层评完再选最佳组合。[评分规则](search-rules.zh-CN.md#金属候选评分)
- **b · 分层搜索**　各初始结构独立搜索，保留各自首个成功层的全部有效候选。所有层均无解时沿红线重试。[重试顺序](search-rules.zh-CN.md#共振恢复策略)
- **c · 配体准备**　金属坐标可打破平局。例如，羧酸根的两个氧均符合条件时，优先将负电荷分给靠近金属的氧。[准备规则](search-rules.zh-CN.md#无金属准备种子枚举与恢复层)
- **d · 共振搜索**　沿共轭键移动电子并去重。仅对满足电荷、未配对电子数和局部成键几何要求的图排序。

[重建模型与适用范围](../explanation/reconstruction-model.zh-CN.md) · [搜索与排序规则](search-rules.zh-CN.md) · [后端验证](../development/backend-validation.zh-CN.md) · [制图源文件与生成步骤](../assets/README.zh-CN.md#基准测试与算法插图)
