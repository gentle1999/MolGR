# 从 Molfile 或 SDF 评测重建

已有带坐标的分子文件时，可以直接用其中的坐标重建，再与文件中的分子图比较。下面以仓库中的金属配合物为例。[样例目录](../../tests/data/sdf/) · [English](README.md)

## 运行单个结构

在仓库根目录激活评测环境，运行钼配合物 `MoNNMo.sdf`。首次使用时，先[创建评测环境](../README.zh-CN.md#环境)。

```bash
source .venv-benchmark/bin/activate
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf/MoNNMo.sdf --limit 1 \
  --out benchmarks/_runs/molfile-demo
```

在输出目录的 `results.csv` 中，同一个 `case_idx` 对应七种方法的七条记录。可以先看 `evaluator_decision` 比较各方法，再用 `error` 查看某次尝试的错误。`summary.csv` 按方法汇总数量和耗时。[CSV 字段与匹配率分母](../README.zh-CN.md#结果解读)

## 运行一组文件

把 `--input` 换成目录即可递归扫描。运行器收集 `.mol`、`.molfile` 和 `.sdf`，按路径排序后应用 `--limit`。例如，下例最多读取 5 个文件。

```bash
python -m benchmarks.molfile_xyz_benchmark.run \
  --input tests/data/sdf --limit 5 \
  --out benchmarks/_runs/molfile-first-five
```

每个文件生成一个样本。对于一个内含多条记录的 SDF，入口只读取第一条；需要逐条比较时，为每个结构准备单独的文件。

## 坐标与参考图

1. RDKit 读取源分子，保留文件中的显式氢，检查是否有构象坐标。读取时使用 `sanitize=False`、`removeHs=False` 和 `strictParsing=False`。
2. 从源分子计算总形式电荷和自由基电子数，将已有坐标转为 XYZ。各方法从这组坐标重建，评分使用同一文件的源 RDKit 分子图。
3. 若文件无法解析或缺少构象坐标，运行器为每种方法写一条 `skipped` 记录。可按样本编号在逐例结果中查找原因。[输入处理代码](../../scripts/molgr_cases_molfile.py)
