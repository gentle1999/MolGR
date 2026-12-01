# MolGR documentation

[简体中文](README.zh-CN.md) · [Project overview](../README.md)

To reconstruct a molecular graph from XYZ, supply coordinates for every atom, including hydrogen, and the total charge and spin multiplicity. The single-molecule API returns an RDKit molecule with the input coordinates.

<a id="tutorials"></a>

## Start

- [Run the JEGLOA quickstart](../README.md#quickstart). Paste the complete coordinates, check the Ru formal charge and both Se–C bonds, and compare seven methods on the same structure.
- [Follow the 338-S tutorial](tutorials/first-reconstruction.md). Reconstruct an Fe–Pd–Fe complex from XYZ and draw its 24 coordination bonds with rdkit-dof and view the result in a browser.

<a id="how-to-guides"></a>

## Work with your own structures

| Task | Guide |
| --- | --- |
| Choose a backend or configure a single call | [Reconstruction guides](usage/USAGE.md) |
| Split a large input into batches, preserve order, or use a process pool | [Process XYZ files in batches](usage/batches.md) |
| Identify the failing stage, check multiplicity, or inspect a suspicious result | [Diagnose a failed reconstruction](usage/diagnostics.md) |

<a id="explanation"></a>

## Understand the method and its results

The [reconstruction model](explanation/reconstruction-model.md) explains how charge and multiplicity constrain the metal and ligand assignments. The [architecture overview](architecture/ALGORITHM_ARCHITECTURE.md) traces an input to the RDKit output. The [search and ranking rules](architecture/search-rules.md) describe retries and candidate selection.

Use the [five-dataset results](benchmarks/results.md) to compare reference-graph matches and reconstruction time by molecule type. The [scoring protocol](../benchmarks/dataset_xyz_benchmark/protocol.md) defines eligibility and matches. The [reproduction guide](../benchmarks/dataset_xyz_benchmark/README.md) covers preparation, execution, and reporting.

<a id="reference"></a>

## Look up an interface

- [Reconstruction API](reference/api.md) lists signatures, defaults, return values, and diagnostic codes.
- [SMILES round trips](smiles-roundtrip.md) describes explicit hydrogen nodes, aromaticity, and stereochemistry.
- [Graph equivalence](evaluator-contract.md) defines comparison rules, search budgets, and the three possible decisions.

## Develop and release MolGR

[Preview the documentation site](development/DEVELOPMENT.md#build-and-preview-the-documentation-site) · [Build and test](development/DEVELOPMENT.md) · [Backend validation](development/backend-validation.md) · [Reproduce the figures](assets/README.md) · [Release procedures](release/DEVELOPMENT_RELEASE_GUIDE.md)

These pages describe this checkout. For an installed release, read the documentation at its [version tag](https://github.com/gentle1999/MolGR/tags).
