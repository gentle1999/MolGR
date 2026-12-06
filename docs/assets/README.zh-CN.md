# 文档插图

## README 重建对比

首页的两行分别使用[双核钼配合物 MoNNMo](../../tests/data/sdf/MoNNMo.sdf) 和 [Fe–Pd–Fe 配合物 338-S 的 XYZ](../../tests/data/xyz/338-S.xyz)。338-S 的参考结构取自 [SDF 的 `SOURCE_SMILES` 属性](../../tests/data/sdf/338-S.sdf)。

[构建开发环境](../development/DEVELOPMENT.zh-CN.md)后，在仓库根目录运行以下命令。脚本从坐标重建分子，对照参考结构检查配位键、电荷和坐标，再用 rdkit-dof 绘制[对比图](molgr-reconstruction.svg)。左列展示 RDKit 在键级分配失败时留下的中间结构，中列是 XYZ 输入，右列是 MolGR 输出。

```bash
uv run --no-sync python scripts/render_readme_hero.py
```

## 快速开始对照图

[JEGLOA 网格图](jegloa-grid.svg)将参考图单列，各算法的输出均使用原 XYZ 坐标，并保留六个显式氢。RDKit 一栏展示报错时留下的结构，YARP 的首选 Lewis 图按输入原子顺序使用原 XYZ 坐标绘制。ARC 和 cell2mol v2 均未返回分子图。

在装有 rdkit-dof 和全部对照算法的[评测环境](../../benchmarks/README.zh-CN.md)中，按[复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)准备 `.local/datasets/benchmark-cases/tmqmg-corrected.sqlite`，然后从仓库根目录生成网格图。

```bash
python -m scripts.render_jegloa_grid
```

## 基准测试与算法插图

| 图件 | 来源或生成方式 |
| --- | --- |
| [基准测试结果图](benchmark.svg) | [本次评测结果、指标说明与冻结数据](../benchmarks/results.zh-CN.md) |
| [完整架构图](../architecture/ALGORITHM_ARCHITECTURE.zh-CN.md) | 在装有 Matplotlib 的环境中运行 `python scripts/render_algorithm_architecture.py` |
| [搜索规则示例](../architecture/search-rules.zh-CN.md) | 在评测环境中运行 `python -m scripts.render_search_examples` |
