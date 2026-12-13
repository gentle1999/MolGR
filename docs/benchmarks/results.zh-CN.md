# 七个数据集的重建结果

[English](results.md)

十种实现在同一环境下处理了七个数据集的 566,800 条输入。匹配率仅统计参考图通过核验的 566,540 条输入。

表中为 **Top-1 / Top-10 匹配率（%）**，按组内 Top-1 降序排列。“—”表示仅返回单图。各库按整体分组，汇总按可评分数加权。

## 仅含单重态的三个数据集

三库共 305,027 条输入，全部可评分。

<!-- singlets_only -->

| 方法 | GEOM-QM9 | GEOM-Drugs | tmQMg-Corrected | 组内汇总 |
| --- | ---: | ---: | ---: | ---: |
| MolGR C++ | 99.970 / 99.972 | **99.706** / **99.707** | **97.121** / **99.223** | **99.212** / **99.709** |
| MolGR Python | 99.970 / 99.972 | **99.706** / **99.707** | 97.081 / 99.175 | 99.202 / 99.697 |
| TMC-LewisGen | **99.981** / — | 99.698 / — | 83.598 / — | 96.026 / — |
| cell2mol | 99.845 / — | 99.009 / — | 84.520 / — | 95.958 / — |
| xyz2mol_tm | 94.075 / — | 99.543 / — | 91.308 / — | 95.215 / — |
| xyzgraph | 95.083 / — | 95.540 / — | 8.446 / — | 74.810 / — |
| Open Babel | 96.931 / — | 92.044 / — | 6.186 / — | 73.937 / — |
| ARC | 99.745 / 99.745 | 92.304 / 92.304 | 0.000 / 0.000 | 73.793 / 73.793 |
| RDKit DetermineBonds | 94.270 / — | 98.119 / — | 0.829 / — | 73.505 / — |
| YARP | 99.914 / 99.926 | 86.850 / 86.886 | 3.615 / 3.617 | 72.930 / 72.948 |

<!-- /singlets_only -->

<details markdown="1">
<summary>三库明细（Top-1、3、5、10，重建结果与耗时）</summary>

[![GEOM-QM9、GEOM-Drugs 和 tmQMg-Corrected 的 Top-k 匹配率、出图情况及重建耗时](../assets/benchmark-singlets.svg)](../assets/benchmark-singlets.svg)

</details>

GEOM-QM9 和 GEOM-Drugs 分别收录小有机分子和类药分子，每个分子取一个构象。[tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected) 提供 71,904 个过渡金属配合物的 Lewis 参考图。

## 含非单重态的四个数据集

四库共 261,773 条输入，其中 261,513 条可评分。BorylXAT-DB、Octa-MK 和 Duan 中的单重态也随整库计入本组。

<!-- contains_non_singlets -->

| 方法 | BorylXAT-DB | BDE | Octa-MK | Duan | 组内汇总 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MolGR C++ | **97.224** / **97.235** | **99.646** / **99.665** | **99.799** / **99.943** | **95.395** / **98.822** | **99.520** / **99.577** |
| MolGR Python | **97.224** / **97.235** | **99.646** / **99.665** | **99.799** / **99.943** | 90.753 / 93.859 | 99.470 / 99.524 |
| xyz2mol_tm | 69.150 / — | 99.156 / — | 99.083 / — | 82.363 / — | 97.954 / — |
| YARP | 94.122 / 94.156 | 99.500 / 99.608 | 3.552 / 3.552 | 0.000 / 0.000 | 96.971 / 97.073 |
| Open Babel | 27.377 / — | 95.523 / — | 0.859 / — | 0.357 / — | 90.921 / — |
| ARC | 3.967 / 3.967 | 91.456 / 91.468 | 0.000 / 0.000 | 0.000 / 0.000 | 86.278 / 86.290 |
| xyzgraph | 51.439 / — | 36.891 / — | 0.516 / — | 2.142 / — | 36.529 / — |
| RDKit DetermineBonds | 46.831 / — | 22.071 / — | 0.687 / — | 0.000 / — | 22.391 / — |
| TMC-LewisGen | 44.662 / — | 0.000 / — | 99.427 / — | 90.646 / — | 3.818 / — |
| cell2mol | 49.584 / — | 0.000 / — | 71.613 / — | 92.074 / — | 3.629 / — |

<!-- /contains_non_singlets -->

<details markdown="1">
<summary>四库明细（Top-1、3、5、10，重建结果与耗时）</summary>

[![BorylXAT-DB、BDE、Octa-MK 和 Duan 的 Top-k 匹配率、出图情况及重建耗时](../assets/benchmark-nonsinglets.svg)](../assets/benchmark-nonsinglets.svg)

</details>

BorylXAT-DB 收录氯原子转移反应中分别优化的硼基自由基、含氯底物、B–Cl 产物和碳自由基。BDE 的 246,323 个含碳双重态自由基片段来自均裂，占本组可评分输入的 94.2%。组间差异还受化学组成影响。cell2mol 在 BDE 上均未出图，其中 246,322 例未找到满足总电荷的分配。

[Octa-MK](https://archive.materialscloud.org/records/6y3x4-np254) 和 [Duan](https://doi.org/10.1021/jacsau.2c00547.s001) 收录配合物在不同自旋态下成对优化的结构。[TMC-SpinPairs](https://github.com/gentle1999/TMC-SpinPairs) 假设配体为闭壳层，用 g-xTB 的 Wiberg 键级核验配体连接并确定整数键级。

6,552 条输入中，21 条未通过末步收敛检查，239 条未通过模板、价态或骨架核验。可评分的 Octa-MK 和 Duan 结构分别为 3,491 和 2,801 条。[Co–Dioxolene](https://github.com/gentle1999/TMC-SpinPairs/tree/main/datasets/co-dioxolene) 的 90 条主集结构单独评测。

## 如何读表和图

**标记规则**

各库和组内汇总分别标出最佳 Top-1。Top-3、Top-5、Top-10 的各自最高值须严格超过最佳 Top-1 才标出。按命中数比较，并列均标出。表中用粗体，图中用粗体加下划线。图中方法名加粗表示 MolGR 后端。

GEOM-QM9 上，TMC-LewisGen 的 Top-1 命中 133,098 条（99.981%）。两个 MolGR 后端的 Top-3、Top-5 和 Top-10 均命中 133,086 条（99.972%），少 12 条。因此仅标出 TMC-LewisGen 的 Top-1。

**匹配与计数**

前 *k* 张图中有任一张与参考图等价，即计一次 Top-*k* 命中。比较允许共振等价，忽略立体化学和金属配位键。堆叠条与匹配率均以可评分输入为分母。

- **Match** 至少一张图命中。
- **Timeout** 重建超时且未返回图。
- **No match** 其余输入，含比较未决的结构。

**重建耗时**

合并各次调用的耗时计算分位数，含失败调用和 260 条无核验参考图的输入。超时按 10,000 ms 计，超时前返回的图仍按原名次评分。每张图的比较另计时，限时 5 秒。MolGR Python 在 Duan 上的 149 次超时均计入耗时，其中 143 条可评分，计入 Timeout。

耗时轴为对数刻度。圆点表示 P50，箱体表示 P25–P75，两端短线表示 P05 和 P95，菱形表示 P99。

## 数据和复现

[分库与分组汇总（CSV）](summary.csv) · [七库总计（CSV）](pooled.csv) · [逐例归档（ZIP）](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip) · [复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md) · [评测软件与版本](../../benchmarks/versions.zh-CN.md)

`timeout` 和 `all_timeout_no_graph` 分别统计可评分输入和全部输入中超时且未出图的次数。MolGR Python 在 tmQMg-Corrected 和 Duan 上分别超时 34 和 149 次。其余 566,617 条输入的候选数、首次命中名次和最终判定在两个后端间均一致。
