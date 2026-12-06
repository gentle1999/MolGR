# Reproduce the five-dataset reconstruction benchmark

To verify the match rates and timings in the figure, download the per-case results. To reconstruct graphs from coordinates yourself, start with “Prepare local data.” The worked example takes BorylXAT-DB from the source download to a match count for RDKit DetermineBonds. [Results and figure](../../docs/benchmarks/results.md) · [简体中文](README.zh-CN.md)

## Reproduce the figure from per-case results

On the MolGR releases page, expand **Assets** and download the ZIP named in the command below and its companion `.zip.sha256` file into the same directory. [MolGR releases](https://github.com/gentle1999/MolGR/releases)

Run these commands in the download directory. Verification requires Python 3, `sha256sum` and `unzip`.

```bash
asset=molgr-benchmark-be425cfcfbce2bdcbeaf37411b920316a19d53e3.zip
sha256sum -c "$asset.sha256" && unzip -q "$asset" -d frozen-benchmark
python3 frozen-benchmark/verify.py
```

The checksum command should print the ZIP filename followed by `OK`. The verifier should finish with `Verified 54 rows against 5,043,456 input/method pairs.` This checks 45 dataset/method combinations and nine pooled rows against the per-case records.

Open `frozen-benchmark/benchmark.svg` for the figure or `summary.csv` for match rates and latency percentiles. Use `call-times.csv` to compare separate single-graph, Top-1 and Top-10 requests on both MolGR backends. To redraw the figure, run `python3 frozen-benchmark/render.py` in an environment with Matplotlib 3.10.9 and Arial.

## Prepare local data

From the MolGR repository root on Linux, create and activate the benchmark environment with uv and Python 3.10. [Environment and dependencies](../README.md#environment)

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

Select a dataset and expand its commands below the table to download the original structures and build a SQLite input database. Use the same database for every method. Omit `--limit-molecules` for a full run.

| Dataset and source | Structures used for scoring | Eligible inputs |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | Small organic molecules, one conformer per parent | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | Drug-like molecules, one conformer per selected parent | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | Individually optimized reactants and products of chlorine transfer | 8,898 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | Carbon-containing doublet radical fragments from bond cleavage | 246,323 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected/tree/aac372de0e859a6daf451084abe84a9ae58ad8e6) | Transition-metal complexes with Lewis reference graphs | 72,040 |

<details class="rule" markdown="1">
<summary>GEOM-QM9 and GEOM-Drugs (one shared 50 GB download)</summary>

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

The GEOM manifests identify the selected conformers. BorylXAT-DB uses component graphs from atom-mapped reactions, BDE uses the SDF bond tables, and tmQMg-Corrected supplies the input multiplicities and Lewis reference graphs. [QM9 conformer manifest](manifests/geom-qm9.csv.gz) · [Drugs conformer manifest](manifests/geom-drugs.csv.gz) · [tmQMg data credits](https://github.com/gentle1999/tmQMg-Corrected/blob/aac372de0e859a6daf451084abe84a9ae58ad8e6/sources/DATA-LICENSE.md)

## Rerun reconstruction and scoring

### Single-graph baselines

After importing BorylXAT-DB, run RDKit DetermineBonds in the same shell. Each structure has a 10 s reconstruction deadline and a separate 5 s comparison deadline. The first command below the variables writes per-case decisions to SQLite. The second produces a JSON summary.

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

To resume an interrupted run, repeat the commands with the same settings and output directory. Change both `cases` and `out` when switching datasets. For another single-graph baseline, set `method` to `openbabel_read_xyz`, `cell2mol_v2`, `xyzgraph_cheminf_full` or `xyz2mol_tm`. [Methods and installation requirements](../README.md)

### Ranked methods

Run the example from the repository root. Set `method` to `molgr_cpp`, `molgr_fallback` (Python), `yarp` or `arc_perceive` in the activated benchmark environment. [Method setup](../README.md#available-methods)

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

All four cutoffs come from one Top-10 call. MolGR uses its own ranking with stereochemistry, coordination-bond assignment and SMILES round-trip checking disabled for these five datasets. YARP returns distinct graphs in native Lewis score order. ARC delivers the perceived graph first, then distinct resonance forms in increasing order of the sum of absolute formal charges, preserving generation order on ties. If ARC expansion times out, candidates delivered within 10 s still enter scoring.

Each candidate has its own 5 s comparison budget. Scoring stops at the first match and continues past a timed-out comparison. Repeat the same command to resume. For a separately timed Top-1 call, use `--top-k 1` and a fresh output directory. Omit `--top-k` to use the single-graph interface.

## Check a new run against the reference

Open the run’s `summary.json` and confirm that `complete` is `true`. Find the row for the same dataset and method in the release archive’s `summary.csv`. First compare the local `eligible_conformers` with the archived `eligible`. The match-rate denominator includes every eligible input, including calls that timed out or returned no graph. [Published results by dataset](../../docs/benchmarks/results.md)

- **Single-graph baselines.** Compare `matched_conformers` with the archived `hits_at_1`. If the counts differ, join the local SQLite `results` table to the archived method CSV on `case_id` and compare `decision` for each input.
- **Ranked methods.** For each cutoff *k*, compare `matches` under `top_k` with `hits_at_k`. Convert `rate` to a percentage before comparing it with `percent_at_k`. To investigate a discrepancy, join the local `case_id` to `id` in the archived method CSV. Compare the rank of the first match (`first_hit`) and the candidate count (local `candidate_count`, archived `graphs`). The local `generation_counts` distinguishes complete calls from partial deliveries before timeout.
- **Reconstruction time.** Compare P50 and P95 for the same call mode across all calls with recorded times. A reconstruction timeout contributes the configured time limit. Reference scoring is timed separately. Check the hardware, worker count and timeout settings before comparing timings.
