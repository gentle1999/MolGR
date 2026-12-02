# 五套数据的重建结果

七种方法各自处理相同的 **560,384 个合格结构**。下图按数据集列出重建结果与耗时。点击可放大。[下载汇总 CSV](results.csv) · [English](results.md)

[![五套数据上七种方法的参考图匹配结果及逐结构重建耗时分布。](../assets/benchmark.svg)](../assets/benchmark.svg)

图中 MolGR C++ 与 Python 的源码版本为 [`b6b93d6`](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4)。

正式版的逐例冻结结果和 SHA-256 校验文件随对应的 [GitHub Release](https://github.com/gentle1999/MolGR/releases) 发布。附件名包含实际评测的完整提交号。

## 如何读图

**左侧看参考图匹配。** 每套数据的名称旁标有合格结构数，也是该组的分母。堆叠条展示匹配、失配、无法判定、无输出图和超时等结果。可按分子类型选择行：有机小分子看 GEOM-QM9，药物样分子看 GEOM-Drugs，硼自由基反应组分看 BorylXAT-DB，单重态金属配合物看 tmQMg-Corrected，有机自由基碎片看 BDE。

**右侧看重建耗时。** 横轴为对数刻度，单位是毫秒。圆点标出中位数，箱体覆盖第 25 至 75 百分位，须线覆盖第 5 至 95 百分位，菱形标出第 99 百分位。失败尝试也参与统计，重建超时按 10 秒计。后续参考图比较另有 5 秒时限，单独计时。

### 核对一行结果

以 tmQMg-Corrected 上的 MolGR C++ 为例。72,040 个合格结构中有 **71,658 个匹配（99.47%）**，另有 362 个失配、20 个无法判定。在汇总 CSV 中找到这一行，还可以核对耗时：

| 图中指标 | CSV 字段 | 该行结果 |
| --- | --- | ---: |
| 匹配率 | `match / eligible × 100%` | 99.47% |
| 重建耗时中位数 | `all_p50_ms` | 26.67 ms |
| 第 95 百分位耗时 | `all_p95_ms` | 104.91 ms |

这里的“匹配”允许共振等价，默认忽略立体标记和金属配位键。若关心配合物的配位环境，需要另外比较配位边。两套 GEOM 数据的参考图由 xyz2mol 赋值，解读同源方法的匹配率时也应考虑参考图的来源。[评分协议](../../benchmarks/dataset_xyz_benchmark/protocol.zh-CN.md)

## 核对和复现

汇总 CSV 每行对应一套数据和一种方法。接口报错后仍返回的图会进入比较，`matches_with_api_error` 记录其中的匹配数。输入索引、运行命令和报告核对步骤见[复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)。

<details class="rule" markdown="1">
<summary>冻结评测的运行环境与源码核验</summary>

MolGR 在 Linux x86-64 上运行，使用 Python 3.10.18、RDKit 2026.03.1 和 Open Babel 3.2.1，每个工作进程使用一个原生线程。归档的 Python 包与图下所列提交一致，按原配置重新编译的 C++ 扩展与五套数据使用的扩展逐字节一致。

</details>
