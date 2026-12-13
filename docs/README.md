# MolGR documentation

[简体中文](README.zh-CN.md) · [Project overview](../README.md)

Supply XYZ coordinates for all atoms including hydrogen, total charge and spin multiplicity. MolGR returns an RDKit molecule with the original coordinates.

<a id="tutorials"></a>

## Start

- [JEGLOA quickstart](../README.md#quickstart) · Check the Ru formal charge and both Se–C bonds across ten implementations.
- [338-S tutorial](tutorials/first-reconstruction.md) · Reconstruct an Fe–Pd–Fe complex from XYZ and render its 24 coordination bonds with rdkit-dof.

<a id="how-to-guides"></a>

## Work with your own structures

| Task | Guide |
| --- | --- |
| Choose a backend or configure a single call | [Reconstruction guides](usage/USAGE.md) |
| Split a large input into batches, preserve order, or use a process pool | [Process XYZ files in batches](usage/batches.md) |
| Identify the failing stage, check multiplicity, or inspect a suspicious result | [Diagnose a failed reconstruction](usage/diagnostics.md) |

<a id="explanation"></a>

## Understand the method and its results

[Model and scope](explanation/reconstruction-model.md) · [Architecture overview](architecture/ALGORITHM_ARCHITECTURE.md) · [Search and ranking rules](architecture/search-rules.md)

[Match rates and timings across seven datasets](benchmarks/results.md) · [Reproduce the benchmark](../benchmarks/dataset_xyz_benchmark/README.md) · [Software and versions](../benchmarks/versions.md)

<a id="reference"></a>

## Look up an interface

[Reconstruction API](reference/api.md) · [SMILES round trips](smiles-roundtrip.md) · [Graph equivalence](evaluator-contract.md)

## Develop and release MolGR

[Preview the documentation site](development/DEVELOPMENT.md#build-and-preview-the-documentation-site) · [Build and test](development/DEVELOPMENT.md) · [Backend validation](development/backend-validation.md) · [Reproduce the figures](assets/README.md) · [Release procedures](release/DEVELOPMENT_RELEASE_GUIDE.md)

These pages track the current source. For a release, see its [version tag](https://github.com/gentle1999/MolGR/tags).
