# MolGR 文档

[English](README.md) · [项目首页](../README.zh-CN.md)

提供所有原子（含氢）的 XYZ 坐标、总电荷和自旋多重度。MolGR 返回保留原始坐标的 RDKit 分子。

<a id="tutorials--教程"></a>

## 入门

- [JEGLOA 快速开始](../README.zh-CN.md#快速开始) · 核对 Ru 形式电荷和两条 Se–C 键，对比十种实现。
- [338-S 教程](tutorials/first-reconstruction.zh-CN.md) · 从 XYZ 重建 Fe–Pd–Fe 配合物，用 rdkit-dof 绘制 24 条配位键。

<a id="how-to-guides--操作指南"></a>

## 处理自己的数据

| 任务 | 从这里开始 |
| --- | --- |
| 更换后端或为单次调用设置选项 | [重建操作指南](usage/USAGE.zh-CN.md) |
| 分块提交大量 XYZ、保持输入顺序或使用多进程 | [批量处理 XYZ 文件](usage/batches.zh-CN.md) |
| 找到失败阶段、核对多重度、处理待审核结果 | [排查重建失败](usage/diagnostics.zh-CN.md) |

<a id="explanation--原理"></a>

## 理解算法与评测结果

[重建模型与适用范围](explanation/reconstruction-model.zh-CN.md) · [算法总览](architecture/ALGORITHM_ARCHITECTURE.zh-CN.md) · [搜索与排序规则](architecture/search-rules.zh-CN.md)

[七库匹配率与耗时](benchmarks/results.zh-CN.md) · [复现评测](../benchmarks/dataset_xyz_benchmark/README.zh-CN.md) · [软件与版本](../benchmarks/versions.zh-CN.md)

<a id="reference--参考"></a>

## 查阅接口

[重建 API](reference/api.zh-CN.md) · [SMILES 往返校验](smiles-roundtrip.zh-CN.md) · [图等价判定](evaluator-contract.zh-CN.md)

## 开发与发布

[预览文档站](development/DEVELOPMENT.zh-CN.md#构建与预览文档站) · [源码构建与测试](development/DEVELOPMENT.zh-CN.md) · [后端验证](development/backend-validation.zh-CN.md) · [文档插图](assets/README.zh-CN.md) · [发布流程](release/DEVELOPMENT_RELEASE_GUIDE.zh-CN.md)

文档对应当前源码。已发布版本的文档见[对应标签](https://github.com/gentle1999/MolGR/tags)。
