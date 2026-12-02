# Reconstruction results across five datasets

[简体中文](results.zh-CN.md)

The benchmark used MolGR commit [`0714b6e`](https://github.com/gentle1999/MolGR/commit/0714b6eac847eaacae8bff0fa66f97f73df87b70). Each of the seven methods processed the same 560,384 eligible structures, for 3,922,688 reconstructions. Match rates use all eligible structures in each dataset as the denominator, including failures, timeouts and inconclusive comparisons.

[![Reference-graph match rates, reconstruction outcomes and runtime distributions for seven methods across five datasets](../assets/benchmark.svg)](../assets/benchmark.svg)

The stacked bars show the share of each outcome. Timeout refers to reconstruction. On the right, reconstruction time per structure is plotted in milliseconds on a logarithmic axis. The dot marks the median, the box spans the 25th to 75th percentiles, the whiskers mark the 5th and 95th percentiles, and the diamond marks the 99th. Select the figure to enlarge it.

## Verify a result

All datasets used the same Docker image and 64 single-threaded workers, each pinned to a physical core. The two Intel Xeon Gold 6530 processors provide 64 physical cores and 128 logical CPUs, with a maximum clock of 4.00 GHz. The runs used Linux x86-64, Python 3.10.18, RDKit 2026.03.1 and Open Babel 3.2.1.

Reconstruction had a 10-second limit and reference comparison a separate 5-second limit. Input timeouts have no reconstruction time. Reconstruction timeouts contribute 10,000 ms to the percentiles. A comparison timeout counts as inconclusive and retains the measured reconstruction time. Scoring allows resonance equivalence and ignores stereo labels and metal coordination edges by default.

Use the accompanying `.sha256` file to verify `molgr-benchmark-0714b6eac847eaacae8bff0fa66f97f73df87b70.zip`. The archive contains a 35-row `summary.csv`. Within each dataset, join the per-method records to `cases.csv` on `case_id`. The provenance JSON for each run identifies the image, installed packages, CPU bindings, input-store hash and extension hash.

[GitHub Releases](https://github.com/gentle1999/MolGR/releases) · [Scoring protocol](../../benchmarks/dataset_xyz_benchmark/protocol.md) · [Reproduction guide](../../benchmarks/dataset_xyz_benchmark/README.md)
