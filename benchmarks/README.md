# Benchmark environment

Set up the environment once in the MolGR repository. Choose a runner according to where your coordinates and reference graphs come from. [简体中文](README.zh-CN.md)

| Input | Coordinates and reference graph | Guide |
| --- | --- | --- |
| Published dataset | Coordinates and reference supplied for that dataset | [Reproduce the five-dataset benchmark](dataset_xyz_benchmark/README.md) |
| List of SMILES | Generate coordinates from each SMILES and compare against the original graph | [SMILES inputs](smiles_xyz_benchmark/README.md) |
| Molfile or SDF | Read the coordinates and graph from the file | [Molfile and SDF inputs](molfile_xyz_benchmark/README.md) |

## Environment

With uv and Python 3.10 available, run these commands from the repository root. The first creates or refreshes the environment. In a new shell, only the activation step is needed.

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

The script uses `python3.10` and creates `.venv-benchmark` by default. MolGR supports Python 3.8 and later. The benchmark environment uses Python 3.10 or 3.11 and NumPy below 2 for compatibility with xyzgraph, cell2mol, and cosymlib. [Dependencies](pyproject.toml) · [Lockfile](uv.lock)

On Linux, `create` builds the ARC perception and resonance modules and their native dependencies in this environment. The first build requires Git, curl, CMake and C/C++ compilers. After activation, run the dataset benchmark with `--method arc_perceive --top-k 10`.

<details class="rule" markdown="1">
<summary>Run one command with uv or switch the current shell</summary>

For one command, use the script’s `run` entry point. For example, display the SMILES runner’s options.

```bash
bash scripts/benchmark_env.sh run python -m benchmarks.smiles_xyz_benchmark.run --help
```

To run several commands with uv, select the benchmark project for the shell and clear its settings when finished.

```bash
eval "$(bash scripts/benchmark_env.sh env)"
uv run --frozen --no-sync python -m benchmarks.smiles_xyz_benchmark.run --help
unset UV_PROJECT UV_PROJECT_ENVIRONMENT UV_PYTHON
```

</details>

## Available methods

The SMILES and Molfile runners try every registered method for each input. The dataset runner selects one method per run with `--method`. To compare the two MolGR backends, run each on the same SQLite input database. [Method registry](smiles_xyz_benchmark/methods/__init__.py)

| Implementation | Method ID |
| --- | --- |
| [MolGR](https://github.com/gentle1999/MolGR) (C++ / Python) | `molgr_cpp` / `molgr_fallback` |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) | `xyz2mol_tm` |
| [YARP 3.0.1](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) | `yarp` |
| [Open Babel](https://github.com/openbabel/openbabel) | `openbabel_read_xyz` |
| [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) | `arc_perceive` |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | `xyzgraph_cheminf_full` |
| [RDKit DetermineBonds](https://github.com/rdkit/rdkit/tree/master/Code/GraphMol/DetermineBonds) | `rdkit_determine_bonds` |
| [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/8dac64f0457e021b0011ef0235d81bcc581511a7) | `cell2mol_v2` |

See the [five-dataset protocol](dataset_xyz_benchmark/README.md#rerun-reconstruction-and-scoring) for native Top-k support, candidate generation and ordering by method.

<details class="rule" markdown="1">
<summary>xyz2mol_tm entry points</summary>

For the five published datasets, the adapter selects the generic or Hückel entry point by element. The Hückel path accepts total charge and preserves coordination bonds. Its upstream SMILES round trip loses coordinates, so the adapter skips coordinate-dependent postprocessing. Timing includes temporary file I/O and serialization. A serialization error can still leave a graph for scoring. [Method inputs and routing](dataset_xyz_benchmark/README.md#single-graph-baselines)

In custom scripts, import the shared method registry before MolGR. It loads RDKit’s Hückel and MolStandardize modules in the order required by the Linux native libraries. Restart in a fresh process if the adapter reports an import-order error.

</details>

<details class="rule" markdown="1">
<summary>cell2mol v2 source and license</summary>

The benchmark uses the upstream v2 branch. Check the license for that revision, including applicable GPL obligations, when enabling or distributing the baseline. [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/v2)

</details>

## Interpret the results

The SMILES and Molfile runners write two CSV files under `--out`. Compare methods in `summary.csv` and look up individual cases in `results.csv`. The five-dataset release provides per-case CSVs and a script to verify the figure. [Reproduce the frozen figure](dataset_xyz_benchmark/README.md#reproduce-the-figure-from-per-case-results)

| Question | Fields | Interpretation |
| --- | --- | --- |
| Which attempt? | `case_idx`, `method_id` | Together these identify one case and method. |
| Is the reference eligible? | `reference_status`, `reference_reason` | Only `valid` enters the denominator. Other references are `excluded` or `unresolved`. |
| Did the graphs match? | `evaluator_decision` | `equivalent`, `not_equivalent`, and `inconclusive` distinguish a match, a mismatch, and an undecided comparison. |
| Did the method report an error? | `status`, `error` | A graph retained after an error can still be compared. Eligible cases without a verdict stay in the denominator. |
| Where was time spent? | `method_ms`, `equivalence_ms` | Method execution and graph comparison are timed separately in milliseconds. |

<details class="rule" markdown="1">
<summary>Audit counts, predicted structures, and timings</summary>

In `summary.csv`, `count` is the eligible reference count. It equals `success_count` + `fail_count` + `inconclusive_count` + `runtime_failure_count`. The last counts attempts without a verdict. API errors are counted separately in `api_error_count`, including matches recorded in `matched_with_errors`.

In `results.csv`, inspect `input_smiles`, `ground_truth_smiles`, and `predicted_smiles` alongside `equivalence_method`. The reconstruction time is `timing_ms_total`. Method-specific timings are available in separate columns and in `timing_ms_breakdown_json`.

</details>
