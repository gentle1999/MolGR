# Benchmark reconstruction from SMILES

Generate 3D coordinates from SMILES with RDKit and test recovery of the source graph. [简体中文](README.zh-CN.md)

## Run the example

[Set up the benchmark environment](../README.md#environment), then run the first ten examples from the repository root.

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.smiles_xyz_benchmark.run \
  --input tests/test_cases.csv --limit 10 \
  --out benchmarks/_runs/smiles-demo
```

With nine methods and ten inputs, `results.csv` contains 90 rows. `summary.csv` gives matches and times by method. [CSV fields and denominators](../README.md#interpret-the-results)

## Use your own SMILES

Point `--input` to a UTF-8 text file with one SMILES per nonempty line.

```text
smiles
CCO
c1ccccc1
```

Optional headers are `smiles`, `canonicalsmiles` or `canonicalsmi`, optionally preceded by `general`. `--limit` applies after blank lines and headers are skipped. [Sample file](../../tests/test_cases.csv)

## Coordinates and reference graph

1. RDKit reads the SMILES, retains the original molecule as the reference, and generates canonical SMILES for the results table.
2. It adds explicit hydrogens, embeds a 3D conformer with a fixed random seed, and optimizes the coordinates with the universal force field (UFF).
3. The runner derives total formal charge and radical-electron count from the hydrogen-complete graph and supplies XYZ to the methods. If preparation fails, each method receives a `skipped` record. [Input preparation](../../scripts/molgr_cases_smiles_csv.py)

<details class="rule" markdown="1">
<summary>Compare runs or measure MolGR C++ batch throughput</summary>

For comparisons, keep inputs, count, method registry and [lockfile](../uv.lock) fixed. Record the Git commit and save outputs separately. By default, samples run serially with parallelism within each MolGR C++ reconstruction. Use `--jobs N` (N > 1) for native batch parallelism across samples.

</details>
