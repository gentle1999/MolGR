# Reconstruction results across five datasets

[简体中文](results.zh-CN.md)

Across 560,384 structures in five datasets, the first graph returned by MolGR C++ matched the reference for 558,526 structures (99.668%). Ranks 2 through 10 recovered another 260, bringing the total to 558,786 (99.715%). In every dataset, the nine implementations appear in descending order of their Top-1 match rate across all 560,384 structures.

[![Top-k reference-graph match rates, reconstruction outcomes and end-to-end times for nine implementations across five datasets](../assets/benchmark.svg)](../assets/benchmark.svg)

**Method sources**  [MolGR](https://github.com/gentle1999/MolGR) (C++ / Python) · [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) · [YARP 3.0.1](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) · [Open Babel](https://github.com/openbabel/openbabel) · [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) · [xyzgraph](https://github.com/aligfellow/xyzgraph) · [RDKit DetermineBonds](https://github.com/rdkit/rdkit/tree/master/Code/GraphMol/DetermineBonds) · [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/8dac64f0457e021b0011ef0235d81bcc581511a7)

GEOM-QM9 covers small organic molecules with up to nine heavy atoms (C, N, O or F). GEOM-Drugs contains drug-like molecules. Both sets use one conformer per selected compound. BorylXAT-DB covers four separately optimized species involved in chlorine transfer, namely the boryl radical, the chlorinated substrate, the chloroboron product and the carbon radical. tmQMg-Corrected contains transition-metal complexes with singlet input multiplicity and curated Lewis graphs. BDE contains carbon-bearing doublet radical fragments from homolytic bond cleavage. [Dataset selection and sources](../../benchmarks/dataset_xyz_benchmark/README.md#prepare-local-data) · [QM9 composition](https://www.quantum-machine.org/datasets/)

## Reading the figure

**Match rates.** An input counts once at Top-k if any of its first *k* candidates is equivalent to its reference graph. The denominator is every eligible input in the dataset. In the outcome bar, Match means at least one of the returned candidates matched, Timeout means reconstruction reached its deadline without delivering a candidate, and No match covers the remaining inputs. The pooled row uses all 560,384 inputs. A dash in a higher Top-k column means the benchmark used a single-graph interface and reports Top-1 only. Scoring allows resonance equivalence and ignores stereochemistry and metal coordination bonds.

**Reconstruction time.** P50, P95 and the box plots use all calls with a recorded end-to-end reconstruction time, including calls that failed or returned no graph. A reconstruction timeout contributes 10,000 ms, even if ARC delivered a candidate before the deadline. Such a candidate is scored in its original position. Reference comparison has a separate 5-second limit per candidate. The pooled percentiles use individual timings from all five datasets. On the logarithmic time axis, the dot marks the median, the box spans P25 to P75, the whiskers span P05 to P95, and the diamond marks P99.

**Reading the emphasis.** Bold method names identify MolGR C++ and MolGR Python in every group. Bold, underlined values mark the highest unrounded match rate in each Top-k column. For example, the two backends tie at all four cutoffs on GEOM-QM9, so all four rates are marked for both.

## Full benchmark asset

The archive `molgr-benchmark-be425cfcfbce2bdcbeaf37411b920316a19d53e3.zip` and its companion `.zip.sha256` contain the per-case results and checksum. The ZIP includes separate single-graph and ranked timings, run provenance and the script for this figure. [Verification and reproduction](../../benchmarks/dataset_xyz_benchmark/README.md)
