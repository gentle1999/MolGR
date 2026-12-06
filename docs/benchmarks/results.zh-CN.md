# 五套数据的重建结果

[English](results.md)

在五个数据集的 560,384 个结构中，MolGR C++ 的首选图有 558,526 例与参考图匹配（99.668%）。将范围扩大到前十个候选后，又有 260 例命中，总计 558,786 例（99.715%）。图中九种实现按全部 560,384 个结构的 Top-1 匹配率从高到低排列，各数据集沿用同一顺序。

[![九种实现在五个数据集上的 Top-k 参考图匹配率、重建结果及端到端耗时](../assets/benchmark.svg)](../assets/benchmark.svg)

**方法源码**  [MolGR](https://github.com/gentle1999/MolGR)（C++ / Python） · [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) · [YARP 3.0.1](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) · [Open Babel](https://github.com/openbabel/openbabel) · [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) · [xyzgraph](https://github.com/aligfellow/xyzgraph) · [RDKit DetermineBonds](https://github.com/rdkit/rdkit/tree/master/Code/GraphMol/DetermineBonds) · [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/8dac64f0457e021b0011ef0235d81bcc581511a7)

GEOM-QM9 收录最多含九个重原子（C、N、O 或 F）的小有机分子，GEOM-Drugs 收录类药分子，两组均为每个入选分子取一个构象。BorylXAT-DB 涵盖氯原子转移反应中分别优化的四类物种，包括硼基自由基、含氯底物、含 B–Cl 键的产物和碳自由基。tmQMg-Corrected 收录输入多重度为单重态、有经校订 Lewis 参考图的过渡金属配合物。BDE 收录化学键均裂产生的含碳双重态自由基片段。[数据筛选与来源](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md#准备本地数据) · [QM9 元素组成](https://www.quantum-machine.org/datasets/)

## 如何读图

**匹配率。** 前 *k* 个候选中只要有一张与参考图等价，该输入在 Top-k 就计为一次命中。分母为该数据集的全部合格输入。堆叠条中，Match 表示至少一张候选图命中，Timeout 表示重建到达时限仍未交付候选，No match 包含其余输入。五库合计以全部 560,384 个输入为分母。Top-3、Top-5、Top-10 栏中的短横线表示该方法以单图接口参评，只报告 Top-1。图比较允许共振等价，忽略立体化学和金属配位键。

**重建耗时。** P50、P95 和箱线图使用所有有端到端重建计时记录的调用，包括失败或未出图的调用。重建超时按 10,000 ms 计。即使 ARC 在超时前交付了候选，整轮耗时也计为 10,000 ms，已交付的候选按原名次评分。参考图评分单独计时，每个候选限时 5 秒。五库合计的分位数由各库的逐例耗时汇集后计算。耗时轴为对数刻度，圆点表示中位数，箱体覆盖 P25 至 P75，两端短线标出 P05 和 P95，菱形表示 P99。

**粗体和下划线。** 每组均以粗体标出 MolGR C++ 和 MolGR Python 两个后端的方法名。各 Top-k 列按未舍入的匹配率比较，所有最高值均加粗并加下划线。例如，两个后端在 GEOM-QM9 的四个截点均并列第一，因此两行的四个匹配率都采用这一标记。

## 完整实验产出

归档名为 `molgr-benchmark-be425cfcfbce2bdcbeaf37411b920316a19d53e3.zip`，配套文件为同名的 `.zip.sha256`。归档收录逐例结果、独立单图与多候选耗时、运行环境和可重绘总图的脚本。[校验与复现步骤](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)
