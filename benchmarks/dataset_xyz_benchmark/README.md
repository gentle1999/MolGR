# Reproduce the seven-dataset reconstruction benchmark

[简体中文](README.zh-CN.md) · [Benchmark results](../../docs/benchmarks/results.md) · [Software and versions](../versions.md)

For a full run, [set up and check all ten implementations](../README.md#environment). In the same terminal, run the data preparation, benchmark and verification commands from the repository root.

<details class="rule" markdown="1">
<summary>Redraw tables and figures only</summary>

`python scripts/render_benchmark.py` updates both language editions and the two SVGs from the [group summary](../../docs/benchmarks/summary.csv). Add `--pdf` for PDF output. The published figures use Matplotlib 3.10.9 and Arial.

</details>

<details class="rule" markdown="1">
<summary>Verify an existing archive offline</summary>

Place the [seven-dataset ZIP](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip) and its [checksum file](../../docs/benchmarks/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip.sha256) in the same directory. Run these commands there with Python 3.10 or later.

```bash
asset=molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip
sha256sum -c "$asset.sha256" &&
  unzip -q "$asset" -d frozen-benchmark &&
  python3 frozen-benchmark/verify.py
```

The verifier reads 60 SQLite result files and six case indexes, checks the 5,665,400 eligible records across 5,668,000 calls, and recomputes the 90 rows in `tables/summary.csv` and ten in `tables/pooled.csv`. This uses only the Python standard library. Regenerating candidates requires the original data below.

</details>

## Prepare local data

Import the datasets into `.local/datasets/seven-datasets/`. A full run uses six SQLite files because Octa-MK and Duan share one.

| Dataset and source | Structures used for scoring | Eligible inputs |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | Small organic molecules, one conformer per parent | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | Drug-like molecules, one conformer per selected parent | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | Individually optimized reactants and products of chlorine transfer | 8,898 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | Carbon-containing doublet radical fragments from bond cleavage | 246,323 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected/tree/55fe3f25ace25a4740fa5e06f8abd338e6d78f94) | Transition-metal complexes with Lewis reference graphs | 71,904 |
| [Octa-MK](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/octa-mk/README.md) | 1,806 pairs of optimized geometries from TMC-SpinPairs | 3,491 |
| [Duan](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/duan/README.md) | 1,470 singlet–quintet pairs from TMC-SpinPairs | 2,801 |

<details class="rule" markdown="1">
<summary>GEOM-QM9 and GEOM-Drugs (one shared 50 GB download)</summary>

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

Join the 74,547 XYZ inputs to the V3000 SDF by `CASE_ID`. Keep the 71,904 singlets with reference graphs (51,756 direct and 20,148 inferred assignments) and preserve `PAIRED_CARBENES` annotations.

```bash
git clone --depth 1 --branch v2026-12-12 \
  https://github.com/gentle1999/tmQMg-Corrected.git \
  .local/datasets/tmqmg-corrected-2026-12-12

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset tmqmg-corrected --source .local/datasets/tmqmg-corrected-2026-12-12 \
  --out .local/datasets/seven-datasets/tmqmg-corrected.sqlite
```

</details>

See the [QM9](manifests/geom-qm9.csv.gz) and [Drugs](manifests/geom-drugs.csv.gz) conformer indexes. BorylXAT-DB references use reaction atom maps, BDE uses SDF bond tables, and tmQMg-Corrected supplies multiplicities and Lewis graphs in its [release](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/sources/DATA-LICENSE.md).

### TMC-SpinPairs

<details class="rule" markdown="1">
<summary>Octa-MK and Duan</summary>

Clone the full [TMC-SpinPairs v2026-12-12](https://github.com/gentle1999/TMC-SpinPairs/tree/d7232d78eff9a0d3659415d13ca49ed72bfd2f44) tree. The standalone SDF omits inputs that failed verification. The importer checks [SHA-256 digests](../versions.md#reference-data-and-verification) for manifests, indexes and input files. No local g-xTB run is needed.

```bash
git clone --depth 1 --branch v2026-12-12 \
  https://github.com/gentle1999/TMC-SpinPairs.git \
  .local/datasets/TMC-SpinPairs

python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset spin-wbo --source .local/datasets/TMC-SpinPairs \
  --out .local/datasets/seven-datasets/spin-wbo.sqlite
```

`spin-wbo.sqlite` joins coordinates, states and graphs by ID, writing `ls` before `hs` for each pair. Of 6,552 inputs, 3,491 Octa-MK and 2,801 Duan structures are scorable. The remaining 260 contribute only to graph output and timing statistics.

</details>

<details class="rule" markdown="1">
<summary>Evaluate Co–Dioxolene separately</summary>

Use the same checkout for [Co–Dioxolene](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/datasets/co-dioxolene/README.md). This separate run includes 90 structures (1–45) and excludes the two 22′ supplements. Quintet references assign three unpaired electrons to Co and one to a ligand.

```bash
python -m benchmarks.dataset_xyz_benchmark.prepare \
  --dataset co-dioxolene --source .local/datasets/TMC-SpinPairs \
  --out .local/datasets/seven-datasets/co-dioxolene.sqlite
```

</details>

<details class="rule" markdown="1">
<summary>Spin-pair data sources and licenses</summary>

Cite the TMC-SpinPairs version and original studies under the [dataset licences](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/sources/DATA-LICENSE.md).

- Octa-MK · [Cho et al.](https://doi.org/10.1039/D5DD00571J) · [Materials Cloud](https://archive.materialscloud.org/records/6y3x4-np254) · CC BY 4.0
- Duan · [Duan et al.](https://doi.org/10.1021/jacsau.2c00547) · [Complexes](https://doi.org/10.1021/jacsau.2c00547.s001) and [OctLig ligand mapping](https://github.com/uiocompcat/tmQMg-L/blob/main/benchmarks/OctLig_tmQMg-L_charge_agreement.csv) · CC BY-NC 4.0
- Co–Dioxolene · [Zahir et al.](https://doi.org/10.1039/D3SC04493A) · CC BY-NC 3.0

</details>

## Rerun reconstruction and scoring

For one task, pass the filename without `.sqlite` and the [method ID](../versions.md) to the [runner](../../scripts/run_benchmark.sh). This example runs MolGR C++ on BorylXAT-DB.

```bash
bash scripts/run_benchmark.sh borylxat molgr_cpp
```

Run all 60 tasks and generate tables and figures.

```bash
bash scripts/run_benchmark.sh
python scripts/render_benchmark.py --from-run .local/reports/seven-datasets
```

Each task saves SQLite records, configuration and `summary.json` under `.local/reports/seven-datasets/`. Repeat with unchanged settings and environment to resume. For a new run, set `RESULTS_DIR` and pass the same path to `--from-run`.

## Verify the results

Compare the files in `export/` with the published [`summary.csv`](../../docs/benchmarks/summary.csv) and [`pooled.csv`](../../docs/benchmarks/pooled.csv). Both SVGs are in the same directory.

| Check | Expected value |
| --- | --- |
| Inputs / eligible references per implementation | 566,800 / 566,540 |
| Three singlet-only datasets | 305,027 / 305,027 |
| Four datasets containing non-singlets | 261,773 / 261,513 |
| Individual task | `complete` is `true` in `summary.json` |
| Per-case decisions | Join `results.case_id` to `cases.id` and inspect `decision` and, for ranked methods, `first_hit` |

Any dataset containing a non-singlet joins the four-dataset group in full. Rates include all scorable inputs, even timeouts, missing graphs and inconclusive comparisons. Timing pools individual calls. Hardware and concurrency affect times and timeout counts.

## Scoring protocol

The ten implementations run sequentially with 64 single-threaded workers and `PYTHONHASHSEED=0`. Reconstruction has a 10 s limit. Candidates delivered before the deadline are scored in their original order. Each comparison has its own 5 s limit. Scoring stops at the first match and continues to the next candidate after a comparison timeout.

The shared evaluator accepts resonance equivalence and ignores stereochemistry and metal coordination edges. The `max_resonance` budget is 100,000 for tmQMg-Corrected, Octa-MK and Duan, and 5,000 for the other four datasets.

<details class="rule" markdown="1">
<summary>Candidate order for the four ranked implementations</summary>

One Top-10 call supplies Top-1, 3, 5 and 10.

- Both MolGR backends keep native ranks with stereochemistry, coordination assignment and SMILES round-trip checks disabled.
- YARP ranks distinct candidates by Lewis score.
- ARC returns its preferred graph first, then distinct resonance forms by increasing sum of absolute formal charges. Ties retain generation order.

</details>

<details class="rule" markdown="1">
<summary>Inputs and adapters for the six single-graph implementations</summary>

RDKit DetermineBonds, Open Babel, xyzgraph, xyz2mol_tm, cell2mol and TMC-LewisGen report only Top-1. [Adapter source](../smiles_xyz_benchmark/methods/)

- xyz2mol_tm selects the generic or Hückel entry point by element. The latter retains coordination bonds and skips postprocessing that requires coordinates lost in the SMILES round trip. Timing includes file I/O and serialization.
- cell2mol and TMC-LewisGen receive XYZ and total charge only. The cell2mol RDKit graph retains explicit hydrogens, formal charges and coordination bonds.
- TMC-LewisGen targets mononuclear transition-metal complexes with closed-shell ligands. Following [equation S17](https://doi.org/10.1021/acs.jcim.6c02278.s001), the adapter subtracts the sum of covalent metal–ligand bond orders from the metal oxidation-state label to obtain the atomic formal charge. Dative bonds contribute zero. The SQLite `detail` field retains the original SMILES and charge conversion data.

</details>
