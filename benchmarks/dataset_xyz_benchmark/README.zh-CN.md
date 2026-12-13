# 复现七库分子图重建评测

[English](README.md) · [评测结果](../../docs/benchmarks/results.zh-CN.md) · [软件与版本](../versions.zh-CN.md)

全量重跑时，按[环境指南](../README.zh-CN.md#环境)安装并检查十种实现，在同一终端从仓库根目录依次准备数据、运行评测和核对结果。

<details class="rule" markdown="1">
<summary>仅重绘图表</summary>

`python scripts/render_benchmark.py` 从[分组汇总表](../../docs/benchmarks/summary.csv)更新中英文结果表和两张 SVG。加 `--pdf` 可导出 PDF。原图使用 Matplotlib 3.10.9 和 Arial。

</details>

<details class="rule" markdown="1">
<summary>离线核验已有归档</summary>

将[七库逐例归档](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip)与[同名校验文件](../../docs/benchmarks/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip.sha256)放在同一目录。在该目录使用 Python ≥3.10 运行核验。

```bash
asset=molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip
sha256sum -c "$asset.sha256" &&
  unzip -q "$asset" -d frozen-benchmark &&
  python3 frozen-benchmark/verify.py
```

`verify.py` 读取 60 份 SQLite 结果和六份输入索引，核对 5,668,000 次调用中的 5,665,400 条可评分记录，并重算 `tables/summary.csv` 的 90 行和 `tables/pooled.csv` 的 10 行。核验只需 Python 标准库。重新生成候选图需要下方的原始数据。

</details>

## 准备本地数据

将数据导入 `.local/datasets/seven-datasets/`。七库共用六个 SQLite 文件，其中 Octa-MK 和 Duan 合用一个。

| 数据集与下载来源 | 评分所用结构 | 合格输入数 |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | 小有机分子，每个母分子取一个构象 | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | 类药分子，每个入选母分子取一个构象 | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | 氯原子转移反应中单独优化的反应物与产物 | 8,898 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | 键均裂产生的含碳双重态自由基片段 | 246,323 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected/tree/55fe3f25ace25a4740fa5e06f8abd338e6d78f94) | 有 Lewis 参考图的过渡金属配合物 | 71,904 |
| [Octa-MK](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/octa-mk/README.md) | TMC-SpinPairs 中的 1,806 对优化几何 | 3,491 |
| [Duan](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/duan/README.md) | TMC-SpinPairs 中的 1,470 对单重态与五重态几何 | 2,801 |

<details class="rule" markdown="1">
<summary>GEOM-QM9 与 GEOM-Drugs（共用一个约 50 GB 的下载文件）</summary>

```bash
mkdir -p .local/datasets/geom
curl --fail --location --continue-at - \
  'https://dataverse.harvard.edu/api/access/datafile/4327252?format=original' \
  --output .local/datasets/geom/rdkit_folder.tar.gz

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset geom-qm9 --source .local/datasets/geom/rdkit_folder.tar.gz \
  --out .local/datasets/seven-datasets/geom-qm9.sqlite
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset geom-drugs --source .local/datasets/geom/rdkit_folder.tar.gz \
  --out .local/datasets/seven-datasets/geom-drugs.sqlite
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
  --out .local/datasets/seven-datasets/borylxat.sqlite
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
  --out .local/datasets/seven-datasets/bde.sqlite
```

</details>

<details class="rule" markdown="1">
<summary id="tmqmg-corrected">tmQMg-Corrected</summary>

按 V3000 SDF 的 `CASE_ID` 对齐 74,547 条 XYZ，仅取有参考图的 71,904 个单重态配合物（直接赋值 51,756 个，推断赋值 20,148 个）。保留 `PAIRED_CARBENES` 标注。

```bash
git clone --depth 1 --branch v2026-12-12 \
  https://github.com/gentle1999/tmQMg-Corrected.git \
  .local/datasets/tmqmg-corrected-2026-12-12

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset tmqmg-corrected --source .local/datasets/tmqmg-corrected-2026-12-12 \
  --out .local/datasets/seven-datasets/tmqmg-corrected.sqlite
```

</details>

GEOM 构象见 [QM9 索引](manifests/geom-qm9.csv.gz)和 [Drugs 索引](manifests/geom-drugs.csv.gz)。BorylXAT-DB 的参考图来自反应原子映射，BDE 来自 SDF 键表，tmQMg-Corrected 的多重度和 Lewis 图来自[发布数据](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/sources/DATA-LICENSE.md)。

### TMC-SpinPairs

<details class="rule" markdown="1">
<summary>Octa-MK 和 Duan</summary>

检出完整的 [TMC-SpinPairs v2026-12-12](https://github.com/gentle1999/TMC-SpinPairs/tree/d7232d78eff9a0d3659415d13ca49ed72bfd2f44)。单独的 SDF 包缺少未通过核验的输入。导入器按 [SHA-256](../versions.zh-CN.md#参考数据与核验) 核对清单、索引和输入文件，无需重跑 g-xTB。

```bash
git clone --depth 1 --branch v2026-12-12 \
  https://github.com/gentle1999/TMC-SpinPairs.git \
  .local/datasets/TMC-SpinPairs

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset spin-wbo --source .local/datasets/TMC-SpinPairs \
  --out .local/datasets/seven-datasets/spin-wbo.sqlite
```

`spin-wbo.sqlite` 按 ID 对齐坐标、状态和参考图，每对按 `ls`、`hs` 写入。6,552 条输入中，Octa-MK 有 3,491 条、Duan 有 2,801 条可评分。其余 260 条仅统计出图情况和耗时。

</details>

<details class="rule" markdown="1">
<summary>单独评测 Co–Dioxolene</summary>

用同一检出目录单独评测 [Co–Dioxolene](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/co-dioxolene/README.md)。仅取编号 1–45 的 90 条主集结构，排除 22′ 的两条补充结构。五重态参考图将三个未配对电子标在 Co 上，一个标在配体上。

```bash
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset co-dioxolene --source .local/datasets/TMC-SpinPairs \
  --out .local/datasets/seven-datasets/co-dioxolene.sqlite
```

</details>

<details class="rule" markdown="1">
<summary>配合物数据来源与许可</summary>

引用 TMC-SpinPairs 版本和原始研究，遵守[各库许可](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/sources/DATA-LICENSE.md)。

- Octa-MK · [Cho 等](https://doi.org/10.1039/D5DD00571J) · [Materials Cloud](https://archive.materialscloud.org/records/6y3x4-np254) · CC BY 4.0
- Duan · [Duan 等](https://doi.org/10.1021/jacsau.2c00547) · [配合物数据](https://doi.org/10.1021/jacsau.2c00547.s001)与 [OctLig 配体对照表](https://github.com/uiocompcat/tmQMg-L/blob/main/benchmarks/OctLig_tmQMg-L_charge_agreement.csv) · CC BY-NC 4.0
- Co–Dioxolene · [Zahir 等](https://doi.org/10.1039/D3SC04493A) · CC BY-NC 3.0

</details>

## 重跑重建与评分

单项运行时，向[脚本](../../scripts/run_benchmark.sh)传入文件名（省略 `.sqlite`）和[方法标识](../versions.zh-CN.md)。下面在 BorylXAT-DB 上运行 MolGR C++。

```bash
bash scripts/run_benchmark.sh borylxat molgr_cpp
```

运行全部 60 项任务并汇总制图。

```bash
bash scripts/run_benchmark.sh
python scripts/render_benchmark.py --from-run .local/reports/seven-datasets
```

每项任务将 SQLite 记录、配置和 `summary.json` 写入 `.local/reports/seven-datasets/`。参数和环境不变时可重复执行以续跑。新一轮请另设 `RESULTS_DIR`，并将该路径传给 `--from-run`。

## 核对结果

在结果目录的 `export/` 下核对 [`summary.csv`](../../docs/benchmarks/summary.csv) 和 [`pooled.csv`](../../docs/benchmarks/pooled.csv)。两张 SVG 也在该目录。

| 核对项 | 预期值 |
| --- | --- |
| 每种实现的输入数 / 可评分数 | 566,800 / 566,540 |
| 仅含单重态的三库 | 305,027 / 305,027 |
| 含非单重态的四库 | 261,773 / 261,513 |
| 单项任务 | `summary.json` 的 `complete` 为 `true` |
| 逐例判定 | 用 `results.case_id` 关联 `cases.id`，查看 `decision`，多候选方法另查 `first_hit` |

含非单重态的数据集整库归入四库组。匹配率分母包含全部可评分输入，含超时、未出图和比较未决的记录。耗时按逐例记录合并。硬件和并发数会影响耗时与超时数。

## 评分协议

十种实现依次运行，每次使用 64 个单线程工作进程，`PYTHONHASHSEED=0`。重建限时 10 秒，已交付的候选按原顺序评分。每个候选单独限时 5 秒，首次命中即停止，比较超时则继续下一名。

统一判定器允许共振等价，忽略立体化学和金属配位键。tmQMg-Corrected、Octa-MK 和 Duan 的 `max_resonance` 为 100,000，其余四库为 5,000。

<details class="rule" markdown="1">
<summary>四种多候选实现的排序</summary>

同一次 Top-10 调用给出 Top-1、3、5、10。

- MolGR 两个后端均按原生顺序返回，关闭立体化学、配位键赋值和 SMILES 往返检查。
- YARP 按 Lewis 评分返回去重候选。
- ARC 先返回首选图，再按形式电荷绝对值之和升序返回去重共振式，同分保留生成顺序。

</details>

<details class="rule" markdown="1">
<summary>六种单图实现的输入与适配</summary>

RDKit DetermineBonds、Open Babel、xyzgraph、xyz2mol_tm、cell2mol 和 TMC-LewisGen 只计 Top-1。[适配器源码](../smiles_xyz_benchmark/methods/)

- xyz2mol_tm 按元素选择通用或 Hückel 入口。后者保留配位键，跳过 SMILES 往返丢失坐标后无法执行的后处理。文件读写和序列化计入耗时。
- cell2mol 和 TMC-LewisGen 只接收 XYZ 和总电荷。cell2mol 返回的 RDKit 图保留显式氢、形式电荷和配位键。
- TMC-LewisGen 面向闭壳层配体的单核过渡金属配合物。按[补充材料式 S17](https://doi.org/10.1021/acs.jcim.6c02278.s001)，适配器从金属氧化态标签减去金属与配体之间的共价键级之和，得到原子形式电荷。配位键贡献为零。SQLite 的 `detail` 保留原始 SMILES 和电荷转换记录。

</details>
