# Documentation figures

## README reconstruction comparison

The two rows use the [dinuclear MoNNMo fixture](../../tests/data/sdf/MoNNMo.sdf) and the [338-S Fe–Pd–Fe coordinates](../../tests/data/xyz/338-S.xyz). The 338-S reference comes from the [SDF’s `SOURCE_SMILES` property](../../tests/data/sdf/338-S.sdf).

After [building the development environment](../development/DEVELOPMENT.md), run the command below from the repository root. The script reconstructs the graphs from coordinates, checks coordination bonds, charges, and coordinates against the fixtures, and renders the [comparison](molgr-reconstruction.svg) with rdkit-dof. The left column shows RDKit’s intermediate graph when bond-order assignment fails. The center shows the XYZ input and the right column shows MolGR’s output.

```bash
uv run --no-sync python scripts/render_readme_hero.py
```

## Quickstart comparison grid

The [JEGLOA grid](jegloa-grid.svg) gives the reference its own column. Each displayed graph retains the XYZ coordinates and all six explicit hydrogens. The RDKit panel shows the graph left after its error. YARP’s first Lewis graph is drawn at the input coordinates in XYZ atom order. ARC and cell2mol v2 returned no molecule.

Use the [benchmark environment](../../benchmarks/README.md) with rdkit-dof and all comparison methods installed. Follow the [reproduction guide](../../benchmarks/dataset_xyz_benchmark/README.md) to prepare `.local/datasets/benchmark-cases/tmqmg-corrected.sqlite`, then run this command from the repository root.

```bash
python -m scripts.render_jegloa_grid
```

## Benchmark and algorithm figures

| Figure | Source or regeneration command |
| --- | --- |
| [Benchmark results](benchmark.svg) | [Results, metric definitions and frozen data](../benchmarks/results.md) |
| [Full architecture diagram](../architecture/ALGORITHM_ARCHITECTURE.md) | With Matplotlib installed, run `python scripts/render_algorithm_architecture.py`. |
| [Search rule examples](../architecture/search-rules.md) | From the benchmark environment, run `python -m scripts.render_search_examples`. |
