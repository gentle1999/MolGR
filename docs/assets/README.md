# Documentation figures

## README reconstruction comparison

The two rows use the [dinuclear MoNNMo fixture](../../tests/data/sdf/MoNNMo.sdf) and the [338-S Fe–Pd–Fe coordinates](../../tests/data/xyz/338-S.xyz). The 338-S reference comes from the [SDF’s `SOURCE_SMILES` property](../../tests/data/sdf/338-S.sdf).

Run the script from the repository root after [setting up the development environment](../development/DEVELOPMENT.md). It checks coordination bonds, charges and coordinates, then renders the [comparison](molgr-reconstruction.svg) with rdkit-dof. Columns show RDKit’s intermediate graph after bond-order failure, XYZ input and MolGR output.

```bash
uv run --no-sync python scripts/render_readme_hero.py
```

## Quickstart comparison grid

The [JEGLOA grid](jegloa-grid.svg) preserves the coordinates and six explicit hydrogens. cell2mol matches the reference. TMC-LewisGen also matches after formal-charge conversion and exclusion of metal edges. RDKit shows the intermediate graph at failure. ARC returned no graph.

### Reproduce the JEGLOA grid

[Prepare the tmQMg-Corrected database](../../benchmarks/dataset_xyz_benchmark/README.md), activate the [benchmark environment](../../benchmarks/README.md) and run these commands from the repository root. [Software and versions](../../benchmarks/versions.md)

```bash
cases=.local/datasets/seven-datasets/tmqmg-corrected.sqlite
python -m scripts.render_jegloa_grid --cases "$cases" --export cell2mol_v2
python -m scripts.render_jegloa_grid --cases "$cases" --export arc_perceive
python -m scripts.render_jegloa_grid --cases "$cases"
```

## Benchmark and algorithm figures

| Figure | Source or regeneration command |
| --- | --- |
| [Three singlet-only datasets](benchmark-singlets.svg) | [Results and scoring](../benchmarks/results.md) · [Summary table](../benchmarks/summary.csv) |
| [Four datasets containing non-singlets](benchmark-nonsinglets.svg) | [Results and scoring](../benchmarks/results.md) · [Summary table](../benchmarks/summary.csv) |
| [Full architecture diagram](../architecture/ALGORITHM_ARCHITECTURE.md) | With Matplotlib installed, run `python scripts/render_algorithm_architecture.py`. |
| [Search rule examples](../architecture/search-rules.md) | From the benchmark environment, run `python -m scripts.render_search_examples`. |
