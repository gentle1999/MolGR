# 评测环境

[English](README.md) · [软件与版本](versions.zh-CN.md) · [评测结果](../docs/benchmarks/results.zh-CN.md)

| 手里的输入 | 坐标与参考图从哪里来 | 运行指南 |
| --- | --- | --- |
| 发布数据集 | 使用发布的坐标和该数据集指定的参考图 | [复现七库评测](dataset_xyz_benchmark/README.zh-CN.md) |
| [TMC-SpinPairs](https://github.com/gentle1999/TMC-SpinPairs) | 七库评测使用 Octa-MK 和 Duan，Co–Dioxolene 单独评测 | [导入已发布的参考图](dataset_xyz_benchmark/README.zh-CN.md#tmc-spinpairs) |
| 一列 SMILES | 从 SMILES 生成三维坐标，再与原始分子图比较 | [SMILES 输入](smiles_xyz_benchmark/README.zh-CN.md) |
| Molfile 或 SDF | 读取文件中已有的坐标和分子图 | [Molfile / SDF 输入](molfile_xyz_benchmark/README.zh-CN.md) |

## 环境

在 Linux 上准备 uv、Git、curl、CMake 和 C/C++ 编译器。从仓库根目录执行以下命令。

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

`create` 按[锁文件](uv.lock)安装 MolGR 0.1.12 wheel 和 cell2mol 2.0.0-rc1，编译 ARC 分子感知与共振模块。新终端只需重新激活 `.venv-benchmark`。

七库评测还需下载 TMC-LewisGen 源码并检查环境。

```bash
git clone --depth 1 --branch v2.0.0 \
  https://github.com/Reecy-Z/TMC-Lewis-Structure.git .local/upstream/TMC-Lewis-Structure
bash scripts/benchmark_env.sh check
```

已有源码可跳过克隆，将 `TMC_LEWISGEN_ROOT` 设为含 `Lewis-engine-ILP.py` 的目录。`check` 核验版本、源码指纹和 CBC 求解器。检查通过时 JSON 中的 `errors` 为空。

## 可用方法

七库[运行脚本](dataset_xyz_benchmark/README.zh-CN.md#重跑重建与评分)按[方法标识](versions.zh-CN.md)选择单图或 Top-10 接口。SMILES 和 Molfile 默认运行除 TMC-LewisGen 外的九种实现。

<details class="rule" markdown="1">
<summary>在自定义脚本中使用 xyz2mol_tm</summary>

先导入[共享方法注册表](smiles_xyz_benchmark/methods/__init__.py)，再导入 MolGR。注册表会先加载 RDKit 的 Hückel 和 MolStandardize 模块，避免 Linux 原生库加载顺序导致进程崩溃。

</details>

## 结果解读

SMILES 和 Molfile 评测在 `--out` 下写入汇总表 `summary.csv` 和逐例结果 `results.csv`。

| 在逐例结果中查什么 | 字段 | 怎样读 |
| --- | --- | --- |
| 哪个输入、哪种方法 | `case_idx`、`method_id` | 二者共同定位一次尝试。 |
| 参考图能否评分 | `reference_status`、`reference_reason` | 仅 `valid` 进入分母。`excluded` 表示参考已排除，`unresolved` 表示尚不能确定。 |
| 是否匹配 | `evaluator_decision` | `equivalent` 为匹配，`not_equivalent` 为失配，`inconclusive` 为无法判定。 |
| 方法是否报错 | `status`、`error` | 报错后保留的图仍可参加比较。参考合格但没有比较结果的尝试仍计入分母。 |
| 时间花在哪里 | `method_ms`、`equivalence_ms` | 分别查看方法耗时和等价性检查耗时，单位均为毫秒。 |

<details class="rule" markdown="1">
<summary>核对汇总计数、预测结构与分项耗时</summary>

`summary.csv` 中，`count = success_count + fail_count + inconclusive_count + runtime_failure_count`。`api_error_count` 单列接口报错数，其中仍匹配的计入 `matched_with_errors`。

`results.csv` 用 `input_smiles`、`ground_truth_smiles`、`predicted_smiles` 记录输入、参考和预测，`equivalence_method` 记录比较方式。`timing_ms_total` 为重建总耗时，分项见各计时列和 `timing_ms_breakdown_json`。

</details>
