# 后端验证

Python 是重建算法的参考实现。对同一份 XYZ、总电荷、自旋多重度和配置，C++ 后端应选出相同的候选结构。先[编译当前源码](DEVELOPMENT.zh-CN.md#编译环境)，再按要检查的行为选择测试。

| 要检查什么 | 测试比较什么 |
| --- | --- |
| 最终分子图 | [重建回归测试](../../tests/test_backend_reconstruction_regression.py)在启用和关闭配位键处理时分别比较两端的原子、键和三维坐标。 |
| 候选生成与排序 | [候选一致性测试](../../tests/test_cpp_python_metal_candidate_parity.py)逐项比较两端生成的候选、评分和最终选择，可定位首次出现差异的阶段。 |
| C++ 加速选项 | 同一测试文件中的 `test_cpp_all_accelerations_preserve_python_final_smiles` 比较开启加速选项后的结果与 Python 输出。 |

从仓库根目录运行两组测试。pytest 会列出失败的样例；`-rs` 显示跳过测试的原因。

```bash
uv run --no-sync python -m pytest -rs tests/test_backend_reconstruction_regression.py tests/test_cpp_python_metal_candidate_parity.py
```

两端结果一致说明实现吻合。判断重建是否符合独立参考结构，则使用[基准测试评分协议](../../benchmarks/dataset_xyz_benchmark/protocol.zh-CN.md)。
