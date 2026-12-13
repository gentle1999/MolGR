# 评测软件与版本

[English](versions.md) · [下载版本清单（CSV）](versions.csv) · [复现指南](dataset_xyz_benchmark/README.zh-CN.md)

| 软件 | 评测版本 | 运行标识 |
| --- | --- | --- |
| [MolGR C++](https://github.com/gentle1999/MolGR/tree/v0.1.12) | v0.1.12 | `molgr_cpp` |
| [MolGR Python](https://github.com/gentle1999/MolGR/tree/v0.1.12) | v0.1.12 | `molgr_fallback` |
| [TMC-LewisGen](https://github.com/Reecy-Z/TMC-Lewis-Structure/tree/82e41b51ef7f9150289fd718532e6b0b8d1fdab2) | v2.0.0 | `tmc_lewisgen` |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983) | 0.1 | `xyz2mol_tm` |
| [YARP](https://github.com/Savoie-Research-Group/yarp/tree/v3.0.1) | v3.0.1 | `yarp` |
| [ARC](https://github.com/ReactionMechanismGenerator/ARC/tree/08742a03375eabd0f5f9e4dfaea05271eb9bcdb5) | 固定源码 | `arc_perceive` |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | 1.6.10 | `xyzgraph_cheminf_full` |
| [RDKit DetermineBonds](https://github.com/rdkit/rdkit) | 2026.3.1 | `rdkit_determine_bonds` |
| [Open Babel](https://github.com/openbabel/openbabel) | 3.2.1 | `openbabel_read_xyz` |
| [cell2mol](https://github.com/lcmd-epfl/cell2mol/tree/9453962714d218f27386098be9f6ad30344896b7) | [2.0.0-rc1](https://github.com/lcmd-epfl/cell2mol/releases/tag/2.0.0-rc1) | `cell2mol_v2` |

两个重建后端和共用的图等价判定器来自同一份 MolGR wheel。[候选排序与评分](dataset_xyz_benchmark/README.zh-CN.md#评分协议)

<details class="rule" markdown="1">
<summary>源码提交、依赖与校验值</summary>

| 软件 | Git 提交 |
| --- | --- |
| MolGR C++ / Python | `f7f8aa007957bd467218062aad5455ae93db9be3` |
| TMC-LewisGen | `82e41b51ef7f9150289fd718532e6b0b8d1fdab2` |
| xyz2mol_tm | `db2734b084045ef895528c7a3d5040d38da23983` |
| ARC | `08742a03375eabd0f5f9e4dfaea05271eb9bcdb5` |
| cell2mol | `9453962714d218f27386098be9f6ad30344896b7` |

- cell2mol 标签 `2.0.0-rc1` 对应的包版本号为 `2.0.0`。
- TMC-LewisGen 使用 PuLP 3.3.0 和 CBC 2.10.3。
- 版本清单中的 `molgr_python` 和 `arc` 分别对应运行标识 `molgr_fallback` 和 `arc_perceive`。

| 核验对象 | SHA-256 |
| --- | --- |
| [MolGR 0.1.12](https://pypi.org/project/molgr/0.1.12/) Linux x86-64 CPython 3.10 wheel | `bd09e7ce3e7ecf314db96fce68eed6897e96167473ad716706d1973729fd29bc` |
| cell2mol 的 42 个源码、模型和配置文件 | `04d8548570183ff32496845d5e57bc2b204305036d8ff8eb9a74165c8c25be5d` |
| YARP 安装包中的 38 个 Python 文件 | `d2b5009a1b121ad1ba875f1dc8e1913063c7159a188ce8aafb56f9bab4eb2640` |
| YARP 源码压缩包（锁文件） | `e95f60545ec13ea0fd09d07fc375a6cd1b3043e76a5cc3baaa004ef84736a856` |
| CBC 2.10.3 可执行文件 | `2e17077752aa52b06385ad248c9e90bb4f1ce34038c34c94e1012ca6adea5cc7` |

</details>

## 运行环境

十种实现共用 **Python 3.10.18、NumPy 2.2.6 和 SciPy 1.15.3**。ARC 仅编译分子感知与共振模块。[环境检查](README.zh-CN.md#环境)

评测服务器配备两颗 Intel Xeon Gold 6530。每次运行一种实现，使用 64 个单线程工作进程。

## 参考数据与核验

- [tmQMg-Corrected v2026-12-12](https://github.com/gentle1999/tmQMg-Corrected/tree/55fe3f25ace25a4740fa5e06f8abd338e6d78f94) 提供 71,904 张可评分的参考图。[数据署名与许可](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/sources/DATA-LICENSE.md)
- [TMC-SpinPairs v2026-12-12](https://github.com/gentle1999/TMC-SpinPairs/releases/tag/v2026-12-12) 提供经 [g-xTB v2.0.0](https://github.com/grimme-lab/g-xtb/releases/tag/v2.0.0) 校正的 Octa-MK 和 Duan 参考图。Co–Dioxolene 单独评测。[原始来源与许可](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/sources/DATA-LICENSE.md)

[导入数据集](dataset_xyz_benchmark/README.zh-CN.md#准备本地数据) · [查看结果](../docs/benchmarks/results.zh-CN.md)

<details class="rule" markdown="1">
<summary>参考图来源与校验值</summary>

tmQMg-Corrected 使用提交 `55fe3f25ace25a4740fa5e06f8abd338e6d78f94`。README 的 JEGLOA 示例取自 [v2026-11-23](https://github.com/gentle1999/tmQMg-Corrected/tree/aac372de0e859a6daf451084abe84a9ae58ad8e6)。

**配对参考图。** TMC-SpinPairs 使用提交 [`d7232d78eff9a0d3659415d13ca49ed72bfd2f44`](https://github.com/gentle1999/TMC-SpinPairs/tree/d7232d78eff9a0d3659415d13ca49ed72bfd2f44)。校正时按总电荷和多重度设置 `--chrg Q` 和 `--uhf M−1`，用 `--gxtb --wbo --sp` 取得 Wiberg 键级。日志和键级已归档，导入时无需重跑。

| 核验对象 | SHA-256 |
| --- | --- |
| tmQMg-Corrected [manifest.json](https://github.com/gentle1999/tmQMg-Corrected/blob/55fe3f25ace25a4740fa5e06f8abd338e6d78f94/manifest.json) | `46172ec60d96bde10dc9ede57faeb38283b3e7e46b3e8e119bf57d958ddb596c` |
| TMC-SpinPairs [manifest.json](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/manifest.json) | `ae69d63b3749393b77c7ed895902f69cdfbb0fbb043ff3d5a87ab2d443240b13` |
| TMC-SpinPairs [index.csv](https://github.com/gentle1999/TMC-SpinPairs/blob/d7232d78eff9a0d3659415d13ca49ed72bfd2f44/index.csv) | `77bc241dd2fa36f21220e9fce62f62cc8e321fd8359ba01a4383e49ba2bd6e77` |
| `xtb 6.7.1 (f61b916)` | `63ef36c2ca9c1bf4fb0452e755cb2b04371b0236c8776a2769d9ae85f234112f` |

</details>
