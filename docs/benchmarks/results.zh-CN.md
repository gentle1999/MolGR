# 五套数据的重建结果

[English](results.md)

本次评测使用 MolGR 提交 [`0714b6e`](https://github.com/gentle1999/MolGR/commit/0714b6eac847eaacae8bff0fa66f97f73df87b70)。七种方法各自处理了同一批 560,384 个合格结构，共 3,922,688 次重建。匹配率以各数据集的全部合格结构为分母，包括重建失败、超时和比较无法判定的样本。

[![五套数据、七种方法的参考图匹配率、各类重建结果与耗时分布](../assets/benchmark.svg)](../assets/benchmark.svg)

左侧堆叠条给出各类结果的占比，Timeout 指重建超时。右侧为逐结构重建耗时（毫秒，对数轴）。圆点为中位数，箱体覆盖第 25 至 75 百分位，两端短线为第 5 和第 95 百分位，菱形为第 99 百分位。点击图可放大。

## 如何核对结果

五套数据使用同一 Docker 镜像和 64 个单线程工作进程，每个进程绑定一个物理核。服务器配有两颗 Intel Xeon Gold 6530，合计 64 个物理核、128 个逻辑 CPU，最高频率 4.00 GHz。软件环境为 Linux x86-64、Python 3.10.18、RDKit 2026.03.1 和 Open Babel 3.2.1。

重建限时 10 秒，参考图比较另计 5 秒。输入超时单独统计，耗时留空。重建超时按 10,000 ms 计入分位数。比较超时归入无法判定，保留已经测得的重建耗时。图比较允许共振等价，默认忽略立体标记和金属配位键。

用配套的 `.sha256` 文件校验结果归档 `molgr-benchmark-0714b6eac847eaacae8bff0fa66f97f73df87b70.zip`。归档内的 `summary.csv` 有 35 行，各数据集的 `cases.csv` 可按 `case_id` 与各方法的逐例结果关联。每组的 provenance JSON 记录镜像、完整软件依赖、CPU 绑定、输入库及原生扩展哈希。

[GitHub Releases](https://github.com/gentle1999/MolGR/releases) · [评分协议](../../benchmarks/dataset_xyz_benchmark/protocol.zh-CN.md) · [复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)
