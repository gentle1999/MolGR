# Reconstruction results across five datasets

Seven methods each processed the same **560,384 eligible structures**. Select the figure to enlarge it. [Download the summary CSV](results.csv) · [简体中文](results.zh-CN.md)

[![Reference-graph matches and per-structure reconstruction time for seven methods across five datasets.](../assets/benchmark.svg)](../assets/benchmark.svg)

The MolGR C++ and Python results correspond to source commit [`b6b93d6`](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4).

For per-case results, download the frozen archive and SHA-256 checksum attached to the corresponding [GitHub Release](https://github.com/gentle1999/MolGR/releases). The archive name identifies the measured commit.

## Read the figure

**Reference matches are on the left.** The eligible count beside each dataset name is its denominator. Stacked bars show matches, mismatches, inconclusive comparisons, missing graphs, and timeouts. GEOM-QM9 covers small organic molecules, GEOM-Drugs covers drug-like molecules, BorylXAT-DB covers boryl radical reaction components, tmQMg-Corrected covers singlet metal complexes, and BDE covers organic radical fragments.

**Reconstruction times are on the right.** The horizontal axis shows milliseconds on a logarithmic scale. The dot marks the median, the box spans the 25th to 75th percentiles, the whiskers span the 5th to 95th, and the diamond marks the 99th. Failed attempts are included. Reconstruction timeouts contribute 10 seconds. Subsequent reference comparison has a separate 5-second deadline.

### Check one row

MolGR C++ matched **71,658 of 72,040 eligible tmQMg-Corrected structures (99.47%)**. The remaining results were 362 mismatches and 20 inconclusive comparisons. Find this row in the CSV to check the timings as well.

| Figure metric | CSV field or calculation | Result |
| --- | --- | ---: |
| Match rate | `match / eligible × 100%` | 99.47% |
| Median reconstruction time | `all_p50_ms` | 26.67 ms |
| 95th percentile | `all_p95_ms` | 104.91 ms |

Matches allow resonance and ignore stereo labels and metal coordination edges by default. To verify a coordination environment, compare those edges separately. Both GEOM references were assigned by xyz2mol, which matters when interpreting results for related methods. [Scoring protocol](../../benchmarks/dataset_xyz_benchmark/protocol.md)

## Check or reproduce a result

The CSV has one row per dataset and method. A graph returned after an API error still enters comparison. The column `matches_with_api_error` counts such graphs that matched. For input manifests, commands, and report checks, see the [reproduction guide](../../benchmarks/dataset_xyz_benchmark/README.md).

<details class="rule" markdown="1">
<summary>Frozen run environment and source verification</summary>

The MolGR runs used Linux x86-64, Python 3.10.18, RDKit 2026.03.1, and Open Babel 3.2.1, with one native thread per worker. The archived Python package matches the linked commit. Rebuilding its C++ extension with the recorded settings reproduced the binary used across all five datasets byte for byte.

</details>
