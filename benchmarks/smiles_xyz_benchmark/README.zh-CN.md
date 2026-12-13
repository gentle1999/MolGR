# 从 SMILES 评测重建

用 RDKit 从 SMILES 生成三维坐标，检查各方法能否重建原图。[English](README.md)

## 运行样例

[创建评测环境](../README.zh-CN.md#环境)后，在仓库根目录评测示例文件的前 10 个分子。

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.smiles_xyz_benchmark.run \
  --input tests/test_cases.csv --limit 10 \
  --out benchmarks/_runs/smiles-demo
```

默认九种方法各处理 10 个输入，`results.csv` 共 90 条记录。`summary.csv` 按方法汇总匹配数和耗时。[CSV 字段与分母](../README.zh-CN.md#结果解读)

## 换成自己的 SMILES

将 `--input` 指向 UTF-8 文本文件，每个非空行写一个 SMILES。

```text
smiles
CCO
c1ccccc1
```

可选表头为 `smiles`、`canonicalsmiles` 或 `canonicalsmi`，前一行可写 `general`。跳过空行和表头后应用 `--limit`。[示例文件](../../tests/test_cases.csv)

## 坐标与参考图

1. RDKit 解析输入 SMILES，保留源分子作参考，同时生成规范 SMILES 供结果表展示。
2. 给分子加显式氢，用固定随机种子嵌入三维构象，再用 UFF 力场优化坐标。
3. 从含氢结构计算总形式电荷和自由基电子数，生成 XYZ 供各方法重建。若准备失败，该输入在每种方法下都记为 `skipped`。[输入处理代码](../../scripts/molgr_cases_smiles_csv.py)

<details class="rule" markdown="1">
<summary>比较两次运行或测量 MolGR C++ 批量吞吐</summary>

对比运行时，固定输入、条目数、方法注册表和[依赖锁文件](../uv.lock)，记录 Git 提交并分开保存输出。默认逐样本串行，MolGR C++ 在分子内并行。加 `--jobs N`（N > 1）改用原生批处理并行调度样本。

</details>
