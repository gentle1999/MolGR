# Benchmark software and versions

[简体中文](versions.zh-CN.md) · [Software manifest (CSV)](versions.csv) · [Reproduction guide](dataset_xyz_benchmark/README.md)

| Software | Benchmark version | Runner ID |
| --- | --- | --- |
| [MolGR C++](https://github.com/gentle1999/MolGR/tree/v0.1.12) | v0.1.12 | `molgr_cpp` |
| [MolGR Python](https://github.com/gentle1999/MolGR/tree/v0.1.12) | v0.1.12 | `molgr_fallback` |
| [TMC-LewisGen](https://github.com/Reecy-Z/TMC-Lewis-Structure/tree/82e41b51ef7f9150289fd718532e6b0b8d1fdab2) | v2.0.0 | `tmc_lewisgen` |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) | 0.1 | `xyz2mol_tm` |
| [YARP](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) | v3.0.1 | `yarp` |
| [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) | Source snapshot | `arc_perceive` |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | 1.6.10 | `xyzgraph_cheminf_full` |
| [RDKit DetermineBonds](https://github.com/rdkit/rdkit) | 2026.3.1 | `rdkit_determine_bonds` |
| [Open Babel](https://github.com/openbabel/openbabel) | 3.2.1 | `openbabel_read_xyz` |
| [cell2mol](https://github.com/lcmd-epfl/cell2mol/tree/9453962714d218f27386098be9f6ad30344896b7) | [2.0.0-rc1](https://github.com/lcmd-epfl/cell2mol/releases/tag/2.0.0-rc1) | `cell2mol_v2` |

Both backends and the shared graph evaluator use the same MolGR wheel. [Candidate ranking and scoring](dataset_xyz_benchmark/README.md#scoring-protocol)

<details class="rule" markdown="1">
<summary>Source commits, dependencies and checksums</summary>

| Software | Git commit |
| --- | --- |
| MolGR C++ / Python | `f7f8aa007957bd467218062aad5455ae93db9be3` |
| TMC-LewisGen | `82e41b51ef7f9150289fd718532e6b0b8d1fdab2` |
| xyz2mol_tm | `db2734b084045ef895528c7a3d5040d38da23983` |
| ARC | `08742a03375eabd0f5f9e4dfaea05271eb9bcdb5` |
| cell2mol | `9453962714d218f27386098be9f6ad30344896b7` |

- The cell2mol tag `2.0.0-rc1` reports package version `2.0.0`.
- TMC-LewisGen used PuLP 3.3.0 and CBC 2.10.3.
- Manifest method IDs use `molgr_python` for `molgr_fallback` and `arc` for `arc_perceive`.

| File or source | SHA-256 |
| --- | --- |
| [MolGR 0.1.12](https://pypi.org/project/molgr/0.1.12/) Linux x86-64 CPython 3.10 wheel | `bd09e7ce3e7ecf314db96fce68eed6897e96167473ad716706d1973729fd29bc` |
| cell2mol, 42 source, model and configuration files | `04d8548570183ff32496845d5e57bc2b204305036d8ff8eb9a74165c8c25be5d` |
| YARP, 38 installed Python files | `d2b5009a1b121ad1ba875f1dc8e1913063c7159a188ce8aafb56f9bab4eb2640` |
| YARP source archive in the lockfile | `e95f60545ec13ea0fd09d07fc375a6cd1b3043e76a5cc3baaa004ef84736a856` |
| CBC 2.10.3 executable | `2e17077752aa52b06385ad248c9e90bb4f1ce34038c34c94e1012ca6adea5cc7` |

</details>

## Runtime environment

All ten implementations share **Python 3.10.18, NumPy 2.2.6 and SciPy 1.15.3**. Only the ARC perception and resonance modules are compiled. [Environment checks](README.md#environment)

Each implementation ran separately with 64 single-threaded workers on the same dual Intel Xeon Gold 6530 server.

## Reference data and verification

- [tmQMg-Corrected v2026-12-12](https://github.com/gentle1999/tmQMg-Corrected/tree/55fe3f25ace25a4740fa5e06f8abd338e6d78f94) supplies 71,904 reference graphs for scoring. [Data credits and terms](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/sources/DATA-LICENSE.md)
- [TMC-SpinPairs v2026-12-12](https://github.com/gentle1999/TMC-SpinPairs/releases/tag/v2026-12-12) provides Octa-MK and Duan reference graphs calibrated with [g-xTB v2.0.0](https://github.com/grimme-lab/g-xtb/releases/tag/v2.0.0). Co–Dioxolene is evaluated separately. [Sources and terms](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/sources/DATA-LICENSE.md)

[Import datasets](dataset_xyz_benchmark/README.md#prepare-local-data) · [View results](../docs/benchmarks/results.md)

<details class="rule" markdown="1">
<summary>Reference sources and checksums</summary>

The benchmark uses tmQMg-Corrected commit `55fe3f25ace25a4740fa5e06f8abd338e6d78f94`. The README’s JEGLOA example comes from [v2026-11-23](https://github.com/gentle1999/tmQMg-Corrected/tree/aac372de0e859a6daf451084abe84a9ae58ad8e6).

**Spin pairs.** TMC-SpinPairs uses commit [`d7232d78eff9a0d3659415d13ca49ed72bfd2f44`](https://github.com/gentle1999/TMC-SpinPairs/tree/d7232d78eff9a0d3659415d13ca49ed72bfd2f44). Calibration used `--chrg Q` and `--uhf M−1` for the input charge and multiplicity, with `--gxtb --wbo --sp` for Wiberg bond orders. The archive includes logs and bond orders, so importing the references requires no new calculation.

| File or source | SHA-256 |
| --- | --- |
| tmQMg-Corrected [manifest](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/manifest.json) | `46172ec60d96bde10dc9ede57faeb38283b3e7e46b3e8e119bf57d958ddb596c` |
| TMC-SpinPairs [manifest.json](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/manifest.json) | `ae69d63b3749393b77c7ed895902f69cdfbb0fbb043ff3d5a87ab2d443240b13` |
| TMC-SpinPairs [index.csv](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/index.csv) | `77bc241dd2fa36f21220e9fce62f62cc8e321fd8359ba01a4383e49ba2bd6e77` |
| `xtb 6.7.1 (f61b916)` | `63ef36c2ca9c1bf4fb0452e755cb2b04371b0236c8776a2769d9ae85f234112f` |

</details>
