# 从 SMILES 评测重建

给定一列 SMILES，运行器用 RDKit 生成三维坐标，再检查各方法能否从坐标重建原始分子图。这个入口适合用一份小清单做回归检查。[English](README.md)

## 运行样例

在仓库根目录激活评测环境，取示例文件中的前 10 个分子。首次使用时，先[创建评测环境](../README.zh-CN.md#环境)。

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.smiles_xyz_benchmark.run \
  --input tests/test_cases.csv --limit 10 \
  --out benchmarks/_runs/smiles-demo
```

打开输出目录下的 `results.csv`。默认七种方法各尝试 10 个输入，共 70 条记录。`summary.csv` 每种方法一行，给出匹配数和耗时统计。[CSV 字段与匹配率分母](../README.zh-CN.md#结果解读)

## 换成自己的 SMILES

准备一个 UTF-8 文本文件，每个非空行写一个 SMILES，把 `--input` 改为该文件路径。下面是可以直接读取的单列格式：

```text
smiles
CCO
c1ccccc1
```

表头可省略，也可写成 `smiles`、`canonicalsmiles` 或 `canonicalsmi`。若第一行是 `general`，第二行可使用上述任一表头。运行器先跳过空行和表头，再用 `--limit` 截取条目。[仓库示例文件](../../tests/test_cases.csv)

## 坐标与参考图

1. RDKit 解析输入 SMILES，保留源分子作参考，同时生成规范 SMILES 供结果表展示。
2. 给分子加显式氢，用固定随机种子嵌入三维构象，再用 UFF 力场优化坐标。
3. 从含氢结构计算总形式电荷和自由基电子数，生成 XYZ 供各方法重建。若准备失败，该输入在每种方法下都记为 `skipped`。[输入处理代码](../../scripts/molgr_cases_smiles_csv.py)

<details class="rule" markdown="1">
<summary>比较两次运行或测量 MolGR C++ 批量吞吐</summary>

比较两次运行时，使用相同输入、条目数、方法注册表和依赖锁文件，记录 Git 提交并分别保存输出。默认按样本串行运行，MolGR C++ 保留单个分子内部的并行搜索。在命令末尾加 `--jobs N`（N 大于 1），MolGR C++ 改用原生批处理调度多个样本。[评测依赖锁文件](../uv.lock)

</details>
