# 复现五库分子图重建评测

要核对图中的匹配率和耗时，下载逐例结果包即可。要从原子坐标重新生成分子图，请从“准备本地数据”开始。下面用 BorylXAT-DB 和 RDKit 示范如何从下载原始结构一直跑到核对命中数。[结果与总图](../../docs/benchmarks/results.zh-CN.md) · [English](README.md)

## 从逐例结果复现总图

在 MolGR 发布页展开 **Assets**，将下方命令指定的 ZIP 文件和配套的 `.zip.sha256` 校验文件下载到同一目录。[MolGR 发布页](https://github.com/gentle1999/MolGR/releases)

在下载目录运行以下命令。校验只需 Python 3、`sha256sum` 和 `unzip`。

```bash
asset=molgr-benchmark-be425cfcfbce2bdcbeaf37411b920316a19d53e3.zip
sha256sum -c "$asset.sha256" && unzip -q "$asset" -d frozen-benchmark
python3 frozen-benchmark/verify.py
```

第一条校验应显示 ZIP 文件名和 `OK`。最后应看到 `Verified 54 rows against 5,043,456 input/method pairs.`，表示五个数据集上九种实现的 45 行结果及九行合计均与逐例记录一致。

打开 `frozen-benchmark/benchmark.svg` 查看总图，或用 `summary.csv` 查各库匹配率和耗时分位数。比较 MolGR 两个后端分别请求单图、Top-1 和 Top-10 的耗时，请看 `call-times.csv`。如需重绘，在装有 Matplotlib 3.10.9 和 Arial 的环境中运行 `python3 frozen-benchmark/render.py`。

## 准备本地数据

从 MolGR 仓库根目录运行以下命令，创建并激活评测环境。需要 Linux、uv 和 Python 3.10。[环境与依赖](../README.zh-CN.md#环境)

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

选择要跑的数据集，展开表格下方的命令，下载原始结构并生成 SQLite 输入库。各方法共用同一份输入库。复现完整数据集时省略 `--limit-molecules`。

| 数据集与下载来源 | 评分所用结构 | 合格输入数 |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | 小有机分子，每个母分子取一个构象 | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | 类药分子，每个入选母分子取一个构象 | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | 氯原子转移反应中单独优化的反应物与产物 | 8,898 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | 键均裂产生的含碳双重态自由基片段 | 246,323 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected/tree/aac372de0e859a6daf451084abe84a9ae58ad8e6) | 有 Lewis 参考图的过渡金属配合物 | 72,040 |

<details class="rule" markdown="1">
<summary>GEOM-QM9 与 GEOM-Drugs（共用一个约 50 GB 的下载文件）</summary>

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

</details>

<details class="rule" markdown="1">
<summary>BorylXAT-DB</summary>

```bash
mkdir -p .local/datasets/borylxat/21330198
curl --fail --location --continue-at - \
  'https://zenodo.org/records/21330198/files/BorylXAT-DB.db?download=1' \
  --output .local/datasets/borylxat/21330198/BorylXAT-DB.db

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset borylxat --source .local/datasets/borylxat/21330198/BorylXAT-DB.db \
  --out .local/datasets/benchmark-cases/borylxat-optimized.sqlite
```

</details>

<details class="rule" markdown="1">
<summary>BDE</summary>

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

<details class="rule" markdown="1">
<summary id="tmqmg-corrected">tmQMg-Corrected</summary>

```bash
git clone --depth 1 --branch v2026-11-23 \
  https://github.com/gentle1999/tmQMg-Corrected.git \
  .local/datasets/tmqmg-corrected

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset tmqmg-corrected --source .local/datasets/tmqmg-corrected \
  --out .local/datasets/benchmark-cases/tmqmg-corrected.sqlite
```

</details>

GEOM 的入选构象可按索引核对，BorylXAT-DB 使用反应原子映射得到组分参考图，BDE 使用 SDF 键表，tmQMg-Corrected 使用发布版提供的多重度和 Lewis 图。[QM9 构象索引](manifests/geom-qm9.csv.gz) · [Drugs 构象索引](manifests/geom-drugs.csv.gz) · [tmQMg 数据署名](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md)

## 重跑重建与评分

### 单图基线

准备好 BorylXAT-DB 后，在同一个终端运行 RDKit DetermineBonds。每个结构的重建时限为 10 秒，参考图比较另限 5 秒。程序将逐例判定写入 SQLite，再生成汇总 JSON。

```bash
cases=.local/datasets/benchmark-cases/borylxat-optimized.sqlite
out=.local/reports/borylxat-rdkit
method=rdkit_determine_bonds

python -m benchmarks.dataset_xyz_benchmark.run \
  --cases "$cases" --out "$out" --method "$method" \
  --workers 4 --timeout 10 --comparison-timeout 5

python -m benchmarks.dataset_xyz_benchmark.report \
  --cases "$cases" --results "$out/$method.sqlite" --out "$out/summary.json"
```

中断后，用相同参数和输出目录再次运行即可续跑。切换数据集时同时更换 `cases` 和 `out`。更换单图方法时，将 `method` 改为 `openbabel_read_xyz`、`cell2mol_v2`、`xyzgraph_cheminf_full` 或 `xyz2mol_tm`。[方法与安装要求](../README.zh-CN.md)

### 多候选方法

在仓库根目录运行下例。将 `method` 设为 `molgr_cpp`、`molgr_fallback`（Python 后端）、`yarp` 或 `arc_perceive`，在已激活的 benchmark 环境中运行。[评测环境与方法](../README.zh-CN.md#可用方法)

```bash
cases=.local/datasets/benchmark-cases/borylxat-optimized.sqlite
method=molgr_cpp
export PYTHONHASHSEED=0
out=".local/reports/borylxat/$method-top10"

python -m benchmarks.dataset_xyz_benchmark.run \
  --cases "$cases" --out "$out" --method "$method" \
  --top-k 10 --workers 4 --timeout 10 --comparison-timeout 5

python -m benchmarks.dataset_xyz_benchmark.report \
  --cases "$cases" --results "$out/$method.sqlite" --out "$out/summary.json"
```

四个截点都来自同一次 Top-10 调用。MolGR 使用自身排序，对这五个库关闭立体化学分配、配位键分配和 SMILES 往返检查。YARP 按原生 Lewis 评分返回去重候选。ARC 先交付首选图，再按原子形式电荷绝对值之和从小到大返回共振式，同分保留生成顺序，重复图只计一次。ARC 扩展超时时，10 秒内已交付的候选仍参与评分。

每个候选单独限时 5 秒，按顺序比较到首次命中。一项比较超时后继续检查下一名。用相同的参数和目录可续跑。测量独立的 Top-1 调用时，改用 `--top-k 1` 并换输出目录。省略 `--top-k` 运行单图接口。

## 核对新运行的结果

打开本次运行的 `summary.json`，确认 `complete` 为 `true`。在发布包的 `summary.csv` 中找到相同数据集和方法的行，先核对本地 `eligible_conformers` 与归档 `eligible`。匹配率的分母包括全部合格输入，未出图和超时的输入也计入。[各数据集的发布结果](../../docs/benchmarks/results.zh-CN.md)

- **单图基线。** 将 `matched_conformers` 与归档的 `hits_at_1` 对照。若命中数不同，用 `case_id` 关联本地 SQLite 的 `results` 表和归档中的方法 CSV，逐例比较 `decision`。
- **多候选方法。** 对每个截点 *k*，将 `top_k` 中的 `matches` 与 `hits_at_k` 对照，将 `rate` 换算成百分数后与 `percent_at_k` 对照。若有差异，用本地 `case_id` 对齐归档方法 CSV 的 `id`，比较首个命中名次 `first_hit`，以及本地候选数 `candidate_count` 与归档的 `graphs`。需要区分完整返回和超时前仅返回部分候选时，查看本地 `generation_counts`。
- **重建耗时。** 按相同调用模式核对 P50 和 P95，纳入所有有计时记录的调用。重建超时按设定的重建时限计，参考图比较单独计时。比较耗时前，核对硬件、并发数和超时设置。
