# 从 Molfile 或 SDF 评测重建

用 Molfile 或 SDF 中的坐标重建分子，与同一文件中的分子图比较。[样例目录](../../tests/data/sdf/) · [English](README.md)

## 运行单个结构

[创建评测环境](../README.zh-CN.md#环境)后，在仓库根目录运行 `MoNNMo.sdf` 示例。

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf/MoNNMo.sdf --limit 1 \
  --out benchmarks/_runs/molfile-demo
```

`results.csv` 中每个 `case_idx` 默认对应九条记录。用 `evaluator_decision` 查看判定，`error` 查看错误。`summary.csv` 按方法汇总计数和耗时。[CSV 字段与分母](../README.zh-CN.md#结果解读)

## 运行一组文件

`--input` 指向目录时，递归收集 `.mol`、`.molfile` 和 `.sdf` 文件，按路径排序后应用 `--limit`。

```bash
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf --limit 5 \
  --out benchmarks/_runs/molfile-first-five
```

每个文件只读第一条记录。多结构 SDF 需按结构拆分。

## 坐标与参考图

1. RDKit 以 `sanitize=False`、`removeHs=False` 和 `strictParsing=False` 读取源图，保留显式氢并检查构象坐标。
2. 从源图计算总形式电荷和自由基电子数，将坐标转为 XYZ 供重建，以源图评分。
3. 解析失败或缺少坐标时，各方法均记为 `skipped`。按样本编号查原因。[输入处理代码](../../scripts/molgr_cases_molfile.py)
