# 文档插图

## README 重建对比

首页的两行分别使用[双核钼配合物 MoNNMo](../../tests/data/sdf/MoNNMo.sdf) 和 [Fe–Pd–Fe 配合物 338-S 的 XYZ](../../tests/data/xyz/338-S.xyz)。338-S 的参考结构取自 [SDF 的 `SOURCE_SMILES` 属性](../../tests/data/sdf/338-S.sdf)。

[构建开发环境](../development/DEVELOPMENT.zh-CN.md)后，在仓库根目录运行脚本。脚本核对配位键、电荷和坐标，再用 rdkit-dof 绘制[对比图](molgr-reconstruction.svg)。从左到右依次为 RDKit 键级分配失败时的中间图、XYZ 输入和 MolGR 输出。

```bash
uv run --no-sync python scripts/render_readme_hero.py
```

## 快速开始对照图

[JEGLOA 对照图](jegloa-grid.svg)保留原始坐标和六个显式氢。cell2mol 匹配参考图。TMC-LewisGen 经形式电荷转换并忽略金属连接后也匹配。RDKit 展示报错时的中间图，ARC 未返回图。

### 复现 JEGLOA 对照图

按[复现指南](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)准备 tmQMg-Corrected 输入库，激活[评测环境](../../benchmarks/README.zh-CN.md)，在仓库根目录依次运行以下命令。[软件与版本](../../benchmarks/versions.zh-CN.md)

```bash
cases=.local/datasets/seven-datasets/tmqmg-corrected.sqlite
python -m scripts.render_jegloa_grid --cases "$cases" --export cell2mol_v2
python -m scripts.render_jegloa_grid --cases "$cases" --export arc_perceive
python -m scripts.render_jegloa_grid --cases "$cases"
```

## 基准测试与算法插图

| 图件 | 来源或生成方式 |
| --- | --- |
| [仅含单重态的三个数据集](benchmark-singlets.svg) | [评测结果与评分口径](../benchmarks/results.zh-CN.md) · [汇总表](../benchmarks/summary.csv) |
| [含非单重态的四个数据集](benchmark-nonsinglets.svg) | [评测结果与评分口径](../benchmarks/results.zh-CN.md) · [汇总表](../benchmarks/summary.csv) |
| [完整架构图](../architecture/ALGORITHM_ARCHITECTURE.zh-CN.md) | 在装有 Matplotlib 的环境中运行 `python scripts/render_algorithm_architecture.py` |
| [搜索规则示例](../architecture/search-rules.zh-CN.md) | 在评测环境中运行 `python -m scripts.render_search_examples` |
