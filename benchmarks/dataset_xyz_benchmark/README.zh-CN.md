# 复现数据集评测

先用仓库自带的 30 个结构检查环境。要复现评测图中的某一组结果，准备对应数据集的输入库，再选一个方法运行和汇总。[冻结评测结果](../../docs/benchmarks/results.zh-CN.md) · [评分协议](protocol.zh-CN.md) · [English](README.md)

<a id="数据集"></a>
<a id="参考答案与构象口径"></a>
<a id="重建方法"></a>
<a id="汇总"></a>

## 准备评测环境

在 Linux 上从 MolGR 仓库根目录运行命令。首次使用时创建专用环境，之后在新的终端中只需执行第二行。[评测依赖与可选方法](../README.zh-CN.md#环境)

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

冻结评测的 MolGR 源码对应提交 [`b6b93d6`](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4)。从头复现时可使用仓库提交 [`6dccf7b`](https://github.com/gentle1999/MolGR/commit/6dccf7b8f869edd23da878e95c858cc9c16e8310)，其中的 MolGR 源码相同，评测命令还支持独立设置参考图比较限时。

## 用离线样例跑通流程

下面三个命令依次准备 BorylXAT 样例、用 MolGR C++ 重建、生成报告。临时目录用于保存本次运行，不需要下载数据。

```bash
workdir=$(mktemp -d)
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset borylxat-fixtures --source tests/data/borylxat --out "$workdir/cases.sqlite"
python -m benchmarks.dataset_xyz_benchmark.run \
  --cases "$workdir/cases.sqlite" --method molgr_cpp --workers 1 \
  --timeout 10 --comparison-timeout 5 --out "$workdir/run"
python -m benchmarks.dataset_xyz_benchmark.report \
  --cases "$workdir/cases.sqlite" --results "$workdir/run/molgr_cpp.sqlite" \
  --out "$workdir/run/summary.json"
```

打开 `$workdir/run/summary.json`，确认 `complete` 为 `true`，`eligible_conformers` 和 `matched_conformers` 都是 30。样例报告标记为 `pilot: true`。

## 准备本地数据

每套数据只需准备一次，各方法共用同一份 SQLite 输入库。选择要复现的数据集，展开下载与导入命令。GEOM 的两套数据共用一个约 50 GB 的归档，另需为输入库预留空间。

| 数据集 | 输入库文件名 | 完整导入后的合格结构数 |
| --- | --- | ---: |
| GEOM-QM9 | `geom-qm9.sqlite` | 133,123 |
| GEOM-Drugs | `geom-drugs.sqlite` | 100,000 |
| BorylXAT-DB | `borylxat-optimized.sqlite` | 8,898 |
| BDE | `bde.sqlite` | 246,323 |
| tmQMg-Corrected | `tmqmg-corrected.sqlite` | 72,040 |

输入库统一写入 `.local/datasets/benchmark-cases/`。导入若中断，重新准备时指定新的输出文件。完整评测请省略 `--limit-molecules`。

<details class="rule" markdown="1">
<summary>GEOM-QM9 和 GEOM-Drugs：下载一次，分别生成输入库</summary>

```bash
mkdir -p .local/datasets/geom
curl --fail --location --continue-at - \
  'https://dataverse.harvard.edu/api/access/datafile/4327252?format=original' \
  --output .local/datasets/geom/rdkit_folder.tar.gz

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset geom-qm9 --source .local/datasets/geom/rdkit_folder.tar.gz \
  --out .local/datasets/benchmark-cases/geom-qm9.sqlite
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset geom-drugs --source .local/datasets/geom/rdkit_folder.tar.gz \
  --out .local/datasets/benchmark-cases/geom-drugs.sqlite
```

固定归档为 50,137,579,520 字节，MD5 为 `e8f2168b7050652db22c976be25c450e`。扩展名虽为 `.tar.gz`，内容为未压缩 tar，导入器顺序读取，仅允许 RDKit 分子构造器反序列化。试跑时加 `--limit-molecules N` 会取前 N 个母分子的全部构象。固定评测的实际选择见两个输入索引。[QM9](manifests/geom-qm9.csv.gz) · [Drugs](manifests/geom-drugs.csv.gz)

</details>

<details class="rule" markdown="1">
<summary>BorylXAT-DB：下载并导入优化结构</summary>

```bash
mkdir -p .local/datasets/borylxat/21330198
curl --fail --location --continue-at - \
  'https://zenodo.org/records/21330198/files/BorylXAT-DB.db?download=1' \
  --output .local/datasets/borylxat/21330198/BorylXAT-DB.db

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset borylxat --source .local/datasets/borylxat/21330198/BorylXAT-DB.db \
  --out .local/datasets/benchmark-cases/borylxat-optimized.sqlite
```

导入器按发布记录校验数据库大小和 MD5。若已有旧输入库，用新文件重新导入，以使用各组分独立优化的坐标与反应标注。

</details>

<details class="rule" markdown="1">
<summary>BDE：下载并导入自由基碎片</summary>

```bash
mkdir -p .local/datasets/bde
curl --fail --location --continue-at - \
  https://ndownloader.figshare.com/files/22357962 \
  --output .local/datasets/bde/20200415_radical_database.sdf.gz
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset bde --source .local/datasets/bde/20200415_radical_database.sdf.gz \
  --out .local/datasets/benchmark-cases/bde.sqlite
```

</details>

### tmQMg-Corrected

从独立仓库获取发布版 `v2026-11-23`。已有完整副本时，可直接将准备命令的 `--source` 指向该目录。[固定数据版本](https://github.com/gentle1999/tmQMg-Corrected/tree/aac372de0e859a6daf451084abe84a9ae58ad8e6)

<details class="rule" markdown="1">
<summary>下载、核对提交并导入</summary>

```bash
git clone --depth 1 --branch v2026-11-23 \
  https://github.com/gentle1999/tmQMg-Corrected.git \
  .local/datasets/tmqmg-corrected
git -C .local/datasets/tmqmg-corrected rev-parse HEAD
# aac372de0e859a6daf451084abe84a9ae58ad8e6

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset tmqmg-corrected --source .local/datasets/tmqmg-corrected \
  --out .local/datasets/benchmark-cases/tmqmg-corrected.sqlite
```

</details>

<details class="rule" markdown="1">
<summary>核对发布版覆盖范围、文件和署名</summary>

发布版共有 74,547 个输入，72,040 个有原生 Lewis 参考图。其余 2,507 个只进入覆盖统计，包括 1,189 个硼簇、354 个硼氢桥、770 个缺氢输入和 194 个因电子态证据被排除的输入。发布版收录的单重态配体双自由基照常参与评分。

- **输入与参考图。** 重建只接收 XYZ、源电荷和多重度。评分直接读取校正发布版的原生 Lewis 图。上游原始 SMILES 由 xyz2mol_tm 的 Hückel 方法生成，仓库自带的离线样例是校正发布版的回归子集。[原始数据说明](https://github.com/uiocompcat/tmQMg#data) · [离线样例](../../tests/data/tmqmg/README.md)
- **文件校验。** Layout v4 需要完整的 `data/*.sdf` 和 `evidence/inputs/` 下的 XYZ、JSONL。清单路径相对于发布仓库根目录，清单 SHA-256 为 `ea04563079dfe4344601f6c896e36c24a847a69e4f320ec4f906a69203c3faf3`。导入器验证清单、所读分片、XYZ 身份和原生图哈希，完整导入还核对发布总数。
- **小规模试跑。** 在准备命令中加 `--limit-molecules 10`，并使用新的输入库和结果目录。它按来源顺序取前 10 个母分子，其中可能包含排除项。
- **数据署名。** 新增 Lewis 标注使用 CC BY 4.0。引用 tmQMg 和 tmQMg-Corrected，注明发布版及所作修改。[数据许可与署名要求](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md)

</details>

如需在开发中快速检查 tmQMg 全集，可跳到[原生批处理吞吐](#测量原生批处理吞吐)。

## 测量与续跑

以 GEOM-Drugs 和 MolGR C++ 为例。把 `cases` 换成上表中相应的输入库，并为该数据集指定结果目录。每次只运行一种方法。

```bash
cases=.local/datasets/benchmark-cases/geom-drugs.sqlite
out=.local/reports/dataset-performance/geom-drugs
method=molgr_cpp

python -m benchmarks.dataset_xyz_benchmark.run \
  --cases "$cases" --out "$out" --method "$method" \
  --workers 64 --timeout 10 --comparison-timeout 5
```

**五套数据统一使用 10 秒重建、5 秒参考图比较**，包括 tmQMg-Corrected。每个工作进程绑定一个逻辑 CPU，使用一个原生线程。只核对匹配结果时也可以减少工作进程数，比较耗时则需同时核对硬件和并发配置。

**中断后**，用相同参数和输出目录重跑即可续接已写入的记录。输入哈希、代码、原生扩展、依赖版本、CPU 分配或限时变化时，改用新的结果目录。

运行主机配有两颗 Intel Xeon Gold 6530，共 64 个物理核、128 个逻辑 CPU，最高频率为 4.00 GHz。64 个工作进程优先各占一个物理核。`<方法>-provenance.json` 记录主机名、CPU 拓扑、可用 CPU 和绑定列表、内存和容器限额、内核、Python、已安装包、线程设置、源码提交、输入及原生扩展的 SHA-256。在 Git 归档中运行时，将 `MOLGR_BENCHMARK_COMMIT` 设为归档的完整提交号。Docker 运行还可通过 `MOLGR_BENCHMARK_IMAGE_ID`、`MOLGR_BENCHMARK_NATIVE_BUILD` 和 `MOLGR_BENCHMARK_XYZ2MOL_REVISION` 记录镜像 ID、编译器与构建选项、xyz2mol_tm 提交号。

worker 启动失败时会重试，发送样本编号失败时，样本重新排队。一个 CPU 槽位连续五次启动失败后停用，其余槽位继续工作。冻结汇总的 `input_timeout` 统计输入超时，重建耗时留空。`reconstruction_timeout` 统计重建超时，每例按配置的重建上限计入耗时分位数（本次为 10,000 ms）。参考图比较超时记为无法判定，保留已测得的重建耗时。

<details class="rule" markdown="1">
<summary>切换重建方法</summary>

将上例的 `method` 换成所需方法，随后运行同一条测量命令和下方的汇总命令。

| 方法 | `--method` |
| --- | --- |
| MolGR C++ / Python | `molgr_cpp` / `molgr_fallback` |
| RDKit / Open Babel | `rdkit_determine_bonds` / `openbabel_read_xyz` |
| cell2mol v2 / xyzgraph | `cell2mol_v2` / `xyzgraph_cheminf_full` |
| xyz2mol_tm | `xyz2mol_tm` |

`xyz2mol_tm` 在计时前按 XYZ 中的元素选入口。含上游过渡金属列表中的元素（包括 La 和 Lu）时走 Hückel 路径，其余走通用入口。每条结果的 `upstream_entry` 记录实际入口。单独测试通用入口时可用 `xyz2mol_tm_local`。

cell2mol 输出中仅指定一个元素的 RDKit 查询原子会转为普通原子，保留原子顺序、键、电荷、同位素、立体标记、氢数、自由基数和坐标。有歧义的原子或键查询记为错误。

</details>

<details class="rule" markdown="1">
<summary>计时范围与默认限时</summary>

Linux 入口使用持久的 spawn 工作进程。逐例重建计时包含适配器转换与后处理，输入读取、进程启动、预热和参考图比较另计。省略限时参数时，默认重建限时为 30 秒，比较限时取数据源配置（tmQMg-Corrected 为 60 秒）。显式设置的比较限时可缩短来源限时。

</details>

## 汇总并核对结果

在同一终端中，用刚才的输入库和方法名生成报告。

```bash
python -m benchmarks.dataset_xyz_benchmark.report \
  --cases "$cases" --results "$out/$method.sqlite" \
  --out "$out/$method-summary.json"
```

1. 检查 `complete` 为 `true`、`pilot` 为 `false`，确认处理的是完整数据集。
2. 核对 `eligible_conformers` 与上表一致，再将 `matched_conformers` 与冻结汇总 CSV 中同一数据集、同一方法的 `match` 列比较。[下载汇总 CSV](../../docs/benchmarks/results.csv)
3. 结果有差异时，查看 `<method>.sqlite` 中的逐例判定及工作进程日志。崩溃、超时也会记录，接口报错后仍返回的图会进入比较。运行环境、来源策略和实际限时见 `<method>-provenance.json`。

运行尚未完成时，可给汇总命令加 `--allow-partial` 查看进度。此时报告仍用完整的合格样本数作分母，并标记为未完成。

## 测量原生批处理吞吐

开发时可用以下两个入口检查吞吐。冻结评测图中的逐结构耗时使用上文的 `run` 入口测量。

<details class="rule" markdown="1">
<summary>在 tmQMg-Corrected 全集上检查重建与评分</summary>

```bash
python -m benchmarks.dataset_xyz_benchmark.native_batch \
  --cases .local/datasets/benchmark-cases/tmqmg-corrected.sqlite \
  --workers 8 --checkers 4 \
  --out .local/reports/dataset-performance/tmqmg-corrected-batch
python -m benchmarks.dataset_xyz_benchmark.report \
  --cases .local/datasets/benchmark-cases/tmqmg-corrected.sqlite \
  --results .local/reports/dataset-performance/tmqmg-corrected-batch/molgr_cpp.sqlite \
  --out .local/reports/dataset-performance/tmqmg-corrected-batch/molgr_cpp-summary.json
```

默认用 8 个原生重建线程和 4 个独立的 RDKit 后处理与评分进程，每例重建一次。评分端保留双精度坐标和 MolGR 电子属性。日志给出端到端吞吐，来源与配置相同时可从已写入的批次继续。

</details>

<details class="rule" markdown="1">
<summary>用回归样例测量本机吞吐</summary>

```bash
uv run --frozen python benchmarks/native_batch_throughput.py \
  --mode cpp_batch --workers 0 --items 1000 --repeats 3 --warmup 1
```

`cpp_batch` 测量端到端吞吐。只测原生层时，将 `--mode` 改为 `cpp_native_batch`。

</details>
