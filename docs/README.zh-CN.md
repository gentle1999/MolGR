# MolGR 文档

[English](README.md) · [项目首页](../README.zh-CN.md)

从 XYZ 重建分子图需要每个原子（包括氢）的坐标、体系总电荷和自旋多重度。单分子接口返回带原始坐标的 RDKit 分子。下面按使用目的选择入口。

<a id="tutorials--教程"></a>

## 入门

- [直接运行 JEGLOA 示例](../README.zh-CN.md#快速开始)。复制完整坐标，检查 Ru 的形式电荷和二甲硒醚的两条 Se–C 键，查看七种方法在同一结构上的输出。
- [完成 338-S 教程](tutorials/first-reconstruction.zh-CN.md)。从 XYZ 文件重建 Fe–Pd–Fe 配合物，用 rdkit-dof 绘图，在浏览器中查看它的 24 条配位键。

<a id="how-to-guides--操作指南"></a>

## 处理自己的数据

| 任务 | 从这里开始 |
| --- | --- |
| 更换后端或为单次调用设置选项 | [重建操作指南](usage/USAGE.zh-CN.md) |
| 分块提交大量 XYZ、保持输入顺序或使用多进程 | [批量处理 XYZ 文件](usage/batches.zh-CN.md) |
| 找到失败阶段、核对多重度、处理待审核结果 | [排查重建失败](usage/diagnostics.zh-CN.md) |

<a id="explanation--原理"></a>

## 理解算法与评测结果

[重建模型与适用范围](explanation/reconstruction-model.zh-CN.md)说明体系电荷和多重度如何约束金属与配体的电子分配。[算法总览](architecture/ALGORITHM_ARCHITECTURE.zh-CN.md)展示从坐标到 RDKit 分子的过程，[搜索与排序规则](architecture/search-rules.zh-CN.md)详列搜索何时重试、如何选出候选图。

[五套数据的评测结果](benchmarks/results.zh-CN.md)可按分子类型比较参考图匹配率和重建耗时。[评分协议](../benchmarks/dataset_xyz_benchmark/protocol.zh-CN.md)解释哪些结构进入分母、何时认定匹配。[复现指南](../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)提供数据准备、运行和汇总命令。

<a id="reference--参考"></a>

## 查阅接口

- [重建 API](reference/api.zh-CN.md)列出函数签名、默认值、返回对象及诊断代码。
- [SMILES 往返校验](smiles-roundtrip.zh-CN.md)说明显式氢、芳香性和立体标记的处理。
- [图等价判定](evaluator-contract.zh-CN.md)定义比较规则、搜索预算和三种判定结果。

## 开发与发布

[预览文档站](development/DEVELOPMENT.zh-CN.md#构建与预览文档站) · [源码构建与测试](development/DEVELOPMENT.zh-CN.md) · [后端验证](development/backend-validation.zh-CN.md) · [文档插图](assets/README.zh-CN.md) · [发布流程](release/DEVELOPMENT_RELEASE_GUIDE.zh-CN.md)

以上文档对应当前源码。使用已发布版本时，请查阅对应[版本标签](https://github.com/gentle1999/MolGR/tags)下的文档。
