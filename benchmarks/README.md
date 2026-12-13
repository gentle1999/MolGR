# Benchmark environment

[简体中文](README.zh-CN.md) · [Software and versions](versions.md) · [Benchmark results](../docs/benchmarks/results.md)

| Input | Coordinates and reference graph | Guide |
| --- | --- | --- |
| Published dataset | Coordinates and reference supplied for that dataset | [Reproduce the seven-dataset benchmark](dataset_xyz_benchmark/README.md) |
| [TMC-SpinPairs](https://github.com/gentle1999/TMC-SpinPairs) | Octa-MK and Duan for the seven-dataset study, Co–Dioxolene for a separate comparison | [Import the published references](dataset_xyz_benchmark/README.md#tmc-spinpairs) |
| List of SMILES | Generate coordinates from each SMILES and compare against the original graph | [SMILES inputs](smiles_xyz_benchmark/README.md) |
| Molfile or SDF | Read the coordinates and graph from the file | [Molfile and SDF inputs](molfile_xyz_benchmark/README.md) |

## Environment

On Linux, install uv, Git, curl, CMake and C/C++ compilers. Run these commands from the repository root.

```bash
bash scripts/benchmark_env.sh create
source .venv-benchmark/bin/activate
```

`create` uses the [lockfile](uv.lock) to install the MolGR 0.1.12 wheel and cell2mol 2.0.0-rc1 and build ARC perception and resonance modules. In a new terminal, reactivate `.venv-benchmark`.

For the seven datasets, fetch TMC-LewisGen and check the environment.

```bash
git clone --depth 1 --branch v2.0.0 \
  https://github.com/Reecy-Z/TMC-Lewis-Structure.git .local/upstream/TMC-Lewis-Structure
bash scripts/benchmark_env.sh check
```

To reuse a checkout, skip cloning and point `TMC_LEWISGEN_ROOT` to the directory containing `Lewis-engine-ILP.py`. `check` verifies versions, source fingerprints and CBC. An empty JSON `errors` list indicates success.

## Available methods

The [seven-dataset runner](dataset_xyz_benchmark/README.md#rerun-reconstruction-and-scoring) selects single-graph or Top-10 mode by [method ID](versions.md). SMILES and Molfile runs default to the nine implementations other than TMC-LewisGen.

<details class="rule" markdown="1">
<summary>Using xyz2mol_tm in a custom script</summary>

Import the [shared method registry](smiles_xyz_benchmark/methods/__init__.py) before MolGR. It loads RDKit’s Hückel and MolStandardize modules in the order required by the Linux native libraries.

</details>

## Interpret the results

SMILES and Molfile runs write `summary.csv` (totals) and `results.csv` (individual cases) to `--out`.

| Question | Fields | Interpretation |
| --- | --- | --- |
| Which attempt? | `case_idx`, `method_id` | Together these identify one case and method. |
| Is the reference eligible? | `reference_status`, `reference_reason` | Only `valid` enters the denominator. Other references are `excluded` or `unresolved`. |
| Did the graphs match? | `evaluator_decision` | `equivalent`, `not_equivalent`, and `inconclusive` distinguish a match, a mismatch, and an undecided comparison. |
| Did the method report an error? | `status`, `error` | A graph retained after an error can still be compared. Eligible cases without a verdict stay in the denominator. |
| Where was time spent? | `method_ms`, `equivalence_ms` | Method execution and graph comparison are timed separately in milliseconds. |

<details class="rule" markdown="1">
<summary>Audit counts, predicted structures, and timings</summary>

In `summary.csv`, `count = success_count + fail_count + inconclusive_count + runtime_failure_count`. `api_error_count` tracks API errors separately. `matched_with_errors` counts matches despite errors.

In `results.csv`, compare `input_smiles`, `ground_truth_smiles` and `predicted_smiles`. `equivalence_method` identifies the comparison. `timing_ms_total` gives reconstruction time, with components in separate columns and `timing_ms_breakdown_json`.

</details>
