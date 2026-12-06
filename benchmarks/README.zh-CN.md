# 评测环境

在 MolGR 仓库根目录创建一次专用环境，就可以运行下面三种评测。先按手里的输入选择入口。[English](README.md)

| 手里的输入 | 坐标与参考图从哪里来 | 运行指南 |
| --- | --- | --- |
| 发布数据集 | 使用发布的坐标和该数据集指定的参考图 | [复现五套数据的评测](dataset_xyz_benchmark/README.zh-CN.md) |
| 一列 SMILES | 从 SMILES 生成三维坐标，再与原始分子图比较 | [SMILES 输入](smiles_xyz_benchmark/README.zh-CN.md) |
| Molfile 或 SDF | 读取文件中已有的坐标和分子图 | [Molfile / SDF 输入](molfile_xyz_benchmark/README.zh-CN.md) |

## 环境

准备好 `uv` 和 Python 3.10，在仓库根目录运行以下命令。第一行创建或刷新环境，第二行在当前终端激活环境。以后打开新终端时只需激活一次。

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

默认环境位于 `.venv-benchmark`，脚本默认使用 `python3.10`。MolGR 本身支持 Python 3.8 及以上；评测环境使用 Python 3.10 或 3.11，并限制 NumPy 低于 2，以兼容 xyzgraph、cell2mol 和 cosymlib。[评测依赖](pyproject.toml) · [锁定版本](uv.lock)

在 Linux 上，`create` 会在同一环境中编译 ARC 分子感知、共振和环感知所需的原生模块。首次安装需要 Git、curl、CMake 和 C/C++ 编译器。激活环境后可直接运行 `--method arc_perceive --top-k 10`。

<details class="rule" markdown="1">
<summary>用 uv 运行单条命令或切换当前终端</summary>

单次调用可用脚本的 `run` 入口。例如，查看 SMILES 运行器的参数：

```bash
bash scripts/benchmark_env.sh run python -m benchmarks.smiles_xyz_benchmark.run --help
```

要连续使用 `uv run`，先切换到评测项目，结束后清除项目设置。

```bash
eval "$(bash scripts/benchmark_env.sh env)"
uv run --frozen --no-sync python -m benchmarks.smiles_xyz_benchmark.run --help
unset UV_PROJECT UV_PROJECT_ENVIRONMENT UV_PYTHON
```

</details>

## 可用方法

SMILES 和 Molfile 入口对每个样本依次运行注册的方法。发布数据集入口每次用 `--method` 选择一种。要核对 MolGR 两个后端，可在同一输入库上分别运行 `molgr_cpp` 和 `molgr_fallback`。[共享方法注册表](smiles_xyz_benchmark/methods/__init__.py)

| 实现 | 方法标识 |
| --- | --- |
| [MolGR](https://github.com/gentle1999/MolGR)（C++ / Python） | `molgr_cpp` / `molgr_fallback` |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) | `xyz2mol_tm` |
| [YARP 3.0.1](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) | `yarp` |
| [Open Babel](https://github.com/openbabel/openbabel) | `openbabel_read_xyz` |
| [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) | `arc_perceive` |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | `xyzgraph_cheminf_full` |
| [RDKit DetermineBonds](https://github.com/rdkit/rdkit/tree/master/Code/GraphMol/DetermineBonds) | `rdkit_determine_bonds` |
| [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/8dac64f0457e021b0011ef0235d81bcc581511a7) | `cell2mol_v2` |

各方法的原生 Top-k 支持、候选来源和排序规则见[五库评测协议](dataset_xyz_benchmark/README.zh-CN.md#重跑重建与评分)。

<details class="rule" markdown="1">
<summary>xyz2mol_tm 的重建入口</summary>

在五套发布数据上，适配器会按元素选择通用或 Hückel 入口。Hückel 入口接收总电荷，保留上游返回图中的配位键。上游的 SMILES 往返会丢失坐标，因此适配器跳过依赖坐标的后处理。临时文件读写和序列化计入耗时，仅序列化失败时仍保留已返回的图。[入口选择与输入参数](dataset_xyz_benchmark/README.zh-CN.md#单图基线)

在自定义 Python 脚本中，先导入共享方法注册表，再导入 MolGR。注册表会先加载 RDKit 的 Hückel 和 MolStandardize 模块，避免 Linux 原生库加载顺序导致进程崩溃。若适配器提示加载顺序有误，在新进程中运行。

</details>

<details class="rule" markdown="1">
<summary>cell2mol v2 的来源与许可</summary>

评测依赖使用上游的 v2 分支。启用或分发该基线时，请核对对应版本的许可条款，包括适用的 GPL 义务。[cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/v2)

</details>

## 结果解读

SMILES 和 Molfile 入口均在 `--out` 目录写入两个 CSV。先看 `summary.csv` 比较方法，再按样本编号到 `results.csv` 核对。五库发布资产提供逐例 CSV 和核验脚本。[从逐例结果复现总图](dataset_xyz_benchmark/README.zh-CN.md#从逐例结果复现总图)

| 在逐例结果中查什么 | 字段 | 怎样读 |
| --- | --- | --- |
| 哪个输入、哪种方法 | `case_idx`、`method_id` | 二者共同定位一次尝试。 |
| 参考图能否评分 | `reference_status`、`reference_reason` | 仅 `valid` 进入分母。`excluded` 表示参考已排除，`unresolved` 表示尚不能确定。 |
| 是否匹配 | `evaluator_decision` | `equivalent` 为匹配，`not_equivalent` 为失配，`inconclusive` 为无法判定。 |
| 方法是否报错 | `status`、`error` | 报错后保留的图仍可参加比较。参考合格但没有比较结果的尝试仍计入分母。 |
| 时间花在哪里 | `method_ms`、`equivalence_ms` | 分别查看方法耗时和等价性检查耗时，单位均为毫秒。 |

<details class="rule" markdown="1">
<summary>核对汇总计数、预测结构与分项耗时</summary>

在 `summary.csv` 中，`count` 是参考合格的样本数。它等于匹配（`success_count`）、失配（`fail_count`）、无法判定（`inconclusive_count`）和未取得判定（`runtime_failure_count`）四项之和。`api_error_count` 单独统计接口报错，其中仍匹配的数量记在 `matched_with_errors`。

在 `results.csv` 中，用 `input_smiles`、`ground_truth_smiles` 和 `predicted_smiles` 查看输入、参考及预测的表示，用 `equivalence_method` 核对比较方式。`timing_ms_total` 记录该条重建耗时，各方法提供的分项计时会展开为列，并完整保存在 `timing_ms_breakdown_json`。

</details>
