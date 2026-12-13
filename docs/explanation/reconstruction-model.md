# Reconstruction model and scope

[Explanation](../README.md#explanation) · [简体中文](reconstruction-model.zh-CN.md)

MolGR infers connectivity from interatomic distances. Charge and spin multiplicity constrain bond orders, formal charges and unpaired electrons. The RDKit molecule retains the original coordinates for substructure queries and descriptor calculations.

## Why supply total charge and spin multiplicity?

Atomic formal charges must sum to the input **total charge** Q.

The model sets the target number of unpaired electrons to **spin multiplicity** M minus one. For singlets, this target is zero, so it excludes antiferromagnetically coupled pairs of local radicals.

## Which structures are suitable?

For organic molecules and metal complexes, supply charge, multiplicity and coordinates for every atom, including hydrogen. Distortions can affect bond perception.

One geometry may admit several bond-order or charge assignments. The single-graph interface returns the first choice. The candidate interface returns [ranked alternatives](../architecture/search-rules.md). Establishing the electronic ground state requires independent evidence.
