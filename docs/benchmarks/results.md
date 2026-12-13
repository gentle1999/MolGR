# Reconstruction results across seven datasets

[简体中文](results.zh-CN.md)

Ten implementations ran in the same environment on 566,800 inputs across seven datasets. Match rates use the 566,540 inputs with verified reference graphs.

Tables show **Top-1 / Top-10 match rates (%)**, sorted by pooled Top-1 within each group. A dash marks single-graph methods. Each dataset belongs to one group. Pooled rates weight datasets by scorable input count.

## Three singlet-only datasets

All 305,027 inputs across the three datasets were scorable.

<!-- singlets_only -->

| Method | GEOM-QM9 | GEOM-Drugs | tmQMg-Corrected | Pooled |
| --- | ---: | ---: | ---: | ---: |
| MolGR C++ | 99.970 / 99.972 | **99.706** / **99.707** | **97.121** / **99.223** | **99.212** / **99.709** |
| MolGR Python | 99.970 / 99.972 | **99.706** / **99.707** | 97.081 / 99.175 | 99.202 / 99.697 |
| TMC-LewisGen | **99.981** / — | 99.698 / — | 83.598 / — | 96.026 / — |
| cell2mol | 99.845 / — | 99.009 / — | 84.520 / — | 95.958 / — |
| xyz2mol_tm | 94.075 / — | 99.543 / — | 91.308 / — | 95.215 / — |
| xyzgraph | 95.083 / — | 95.540 / — | 8.446 / — | 74.810 / — |
| Open Babel | 96.931 / — | 92.044 / — | 6.186 / — | 73.937 / — |
| ARC | 99.745 / 99.745 | 92.304 / 92.304 | 0.000 / 0.000 | 73.793 / 73.793 |
| RDKit DetermineBonds | 94.270 / — | 98.119 / — | 0.829 / — | 73.505 / — |
| YARP | 99.914 / 99.926 | 86.850 / 86.886 | 3.615 / 3.617 | 72.930 / 72.948 |

<!-- /singlets_only -->

<details markdown="1">
<summary>Full results, including Top-3, Top-5, outcomes and reconstruction times</summary>

[![Top-k match rates, reconstruction outcomes and reconstruction times for GEOM-QM9, GEOM-Drugs and tmQMg-Corrected](../assets/benchmark-singlets.svg)](../assets/benchmark-singlets.svg)

</details>

GEOM-QM9 covers small organic molecules and GEOM-Drugs covers drug-like molecules, with one conformer per molecule. [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected) provides reference Lewis graphs for 71,904 transition-metal complexes.

## Four datasets containing non-singlets

Of 261,773 inputs across the four datasets, 261,513 were scorable. Singlets in BorylXAT-DB, Octa-MK and Duan stay with their datasets in this group.

<!-- contains_non_singlets -->

| Method | BorylXAT-DB | BDE | Octa-MK | Duan | Pooled |
| --- | ---: | ---: | ---: | ---: | ---: |
| MolGR C++ | **97.224** / **97.235** | **99.646** / **99.665** | **99.799** / **99.943** | **95.395** / **98.822** | **99.520** / **99.577** |
| MolGR Python | **97.224** / **97.235** | **99.646** / **99.665** | **99.799** / **99.943** | 90.753 / 93.859 | 99.470 / 99.524 |
| xyz2mol_tm | 69.150 / — | 99.156 / — | 99.083 / — | 82.363 / — | 97.954 / — |
| YARP | 94.122 / 94.156 | 99.500 / 99.608 | 3.552 / 3.552 | 0.000 / 0.000 | 96.971 / 97.073 |
| Open Babel | 27.377 / — | 95.523 / — | 0.859 / — | 0.357 / — | 90.921 / — |
| ARC | 3.967 / 3.967 | 91.456 / 91.468 | 0.000 / 0.000 | 0.000 / 0.000 | 86.278 / 86.290 |
| xyzgraph | 51.439 / — | 36.891 / — | 0.516 / — | 2.142 / — | 36.529 / — |
| RDKit DetermineBonds | 46.831 / — | 22.071 / — | 0.687 / — | 0.000 / — | 22.391 / — |
| TMC-LewisGen | 44.662 / — | 0.000 / — | 99.427 / — | 90.646 / — | 3.818 / — |
| cell2mol | 49.584 / — | 0.000 / — | 71.613 / — | 92.074 / — | 3.629 / — |

<!-- /contains_non_singlets -->

<details markdown="1">
<summary>Full results, including Top-3, Top-5, outcomes and reconstruction times</summary>

[![Top-k match rates, reconstruction outcomes and reconstruction times for BorylXAT-DB, BDE, Octa-MK and Duan](../assets/benchmark-nonsinglets.svg)](../assets/benchmark-nonsinglets.svg)

</details>

BorylXAT-DB contains separately optimized boryl radicals, chlorinated substrates, B–Cl products and carbon radicals from chlorine atom transfer. BDE contributes 246,323 carbon-containing doublet fragments from homolysis (94.2% of scorable inputs). Chemical composition thus affects comparisons between spin groups. cell2mol returned no graphs on BDE and found no assignment satisfying the total charge in 246,322 cases.

[Octa-MK](https://archive.materialscloud.org/records/6y3x4-np254) and [Duan](https://doi.org/10.1021/jacsau.2c00547.s001) pair geometries optimized for different spin states of each complex. [TMC-SpinPairs](https://github.com/gentle1999/TMC-SpinPairs) assumes closed-shell ligands and uses g-xTB Wiberg bond orders to check ligand connectivity and assign integer bond orders.

Of 6,552 inputs, 21 failed final-step convergence checks and 239 failed template, valence or scaffold checks. This left 3,491 scorable Octa-MK inputs and 2,801 Duan inputs. The 90 main-set [Co–Dioxolene](https://github.com/gentle1999/TMC-SpinPairs/tree/main/datasets/co-dioxolene) structures were evaluated separately.

## Reading the tables and figures

**Highlights**

Each dataset and group highlights the best Top-1. The best Top-3, Top-5 or Top-10 qualifies only if it exceeds the best Top-1. Comparisons use hit counts and include all ties. Tables use bold, figures use bold and underline. Bold method names identify MolGR backends.

On GEOM-QM9, TMC-LewisGen matched 133,098 inputs (99.981%) at Top-1. Both MolGR backends matched 133,086 (99.972%) at Top-3, Top-5 and Top-10. Only TMC-LewisGen earns a highlight.

**Matches and outcomes**

An input counts once at Top-*k* if any of its first *k* graphs matches the reference. Comparison accepts resonance equivalents and ignores stereochemistry and metal coordination bonds. Rates and stacked bars use all scorable inputs.

- **Match** includes inputs with at least one matching graph.
- **Timeout** counts reconstruction timeouts with no graph.
- **No match** covers all other scorable inputs, including inconclusive comparisons.

**Reconstruction time**

Pooled percentiles include failed calls and the 260 inputs without verified references. Timeouts count as 10,000 ms. Graphs returned before timeout retain their ranks. Comparison is timed separately with a 5 s limit per graph. All 149 MolGR Python timeouts on Duan contribute to timing, and the 143 scorable cases count towards Timeout.

On the log scale, dots mark P50, boxes span P25–P75, whiskers mark P05 and P95, and diamonds mark P99.

## Data and reproduction

[Dataset and group totals (CSV)](summary.csv) · [Seven-dataset totals (CSV)](pooled.csv) · [Per-case archive (ZIP)](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip) · [Reproduction guide](../../benchmarks/dataset_xyz_benchmark/README.md) · [Software and versions](../../benchmarks/versions.md)

`timeout` counts timeouts without a graph among scorable inputs. `all_timeout_no_graph` includes all inputs. MolGR Python timed out 34 times on tmQMg-Corrected and 149 times on Duan. Both backends agreed on candidate count, first matching rank and final decision for the remaining 566,617 inputs.
