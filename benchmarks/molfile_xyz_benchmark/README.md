# Benchmark reconstruction from Molfile or SDF

Reconstruct from Molfile or SDF coordinates and compare with the graph in the same file. [Examples](../../tests/data/sdf/) · [简体中文](README.zh-CN.md)

## Run one structure

[Set up the benchmark environment](../README.md#environment) and run the `MoNNMo.sdf` example from the repository root.

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf/MoNNMo.sdf --limit 1 \
  --out benchmarks/_runs/molfile-demo
```

Each `case_idx` has nine rows by default in `results.csv`. Check `evaluator_decision` and `error` for outcomes. `summary.csv` aggregates counts and times by method. [CSV fields and denominators](../README.md#interpret-the-results)

## Run a directory of files

For directory inputs, the runner collects `.mol`, `.molfile` and `.sdf` files recursively, sorts by path and applies `--limit`.

```bash
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf --limit 5 \
  --out benchmarks/_runs/molfile-first-five
```

Only the first record in each file is read. Split multi-record SDFs into separate files for full coverage.

## Coordinates and reference graph

1. RDKit reads the graph with `sanitize=False`, `removeHs=False` and `strictParsing=False`, retaining explicit hydrogens and checking for coordinates.
2. The runner computes total formal charge and radical electron count, converts coordinates to XYZ and scores against the source graph.
3. Parse failures and missing coordinates give `skipped` for each method. Look up the reason by case ID. [Input preparation](../../scripts/molgr_cases_molfile.py)
