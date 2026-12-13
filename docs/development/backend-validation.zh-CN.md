# 后端验证

以 Python 为参考，同一 XYZ、电荷、多重度和配置下，C++ 应选出相同的候选图。测试前先[编译当前源码](DEVELOPMENT.zh-CN.md#编译环境)。

| 要检查什么 | 测试比较什么 |
| --- | --- |
| 最终分子图 | [重建回归测试](../../tests/test_backend_reconstruction_regression.py)在启用和关闭配位键处理时分别比较两端的原子、键和三维坐标。 |
| 候选生成与排序 | [候选一致性测试](../../tests/test_cpp_python_metal_candidate_parity.py)逐项比较两端生成的候选、评分和最终选择，可定位首次出现差异的阶段。 |
| C++ 加速选项 | 同一测试文件中的 `test_cpp_all_accelerations_preserve_python_final_smiles` 比较开启加速选项后的结果与 Python 输出。 |

在仓库根目录运行测试。`-rs` 显示跳过原因。

```bash
uv run --no-sync python -m pytest -rs tests/test_backend_reconstruction_regression.py tests/test_cpp_python_metal_candidate_parity.py
```

与独立参考图的比较方法见[基准测试评分协议](../../benchmarks/dataset_xyz_benchmark/README.zh-CN.md)。
