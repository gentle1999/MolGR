# 批量处理 XYZ 文件

[文档目录](../README.zh-CN.md) · [English](batches.md)

在已安装 MolGR 的仓库根目录运行以下示例。为每个结构分别提供 XYZ 文本、电荷和自旋多重度。

## 批量处理

每项返回 `(request, molecule, status)`。成功时 `status=None`。失败时 `status` 为 `ReconstructionDiagnostics`，`molecule` 通常为 `None`。启用 `return_suspicious` 后也可能返回待审核的分子。

```python
from pathlib import Path
from rdkit import Chem
from molgr import ReconstructionBatchRequest, iter_xyz_to_rdmol_batch

# 在仓库根目录运行；每个请求分别携带电荷和自旋信息。
path = Path("tests/data/tmqmg/reconstruction/ABACAL.xyz")
requests = [
    ReconstructionBatchRequest(
        path.read_text(encoding="utf-8"),
        total_charge=0,
        spin_multiplicity=1,
        request_id=str(path),
    )
]

for request, molecule, status in iter_xyz_to_rdmol_batch(requests):
    if status is not None:
        print(request.request_id, status.code.value, status.stage, status.message)
        continue
    print(Chem.MolToSmiles(molecule))
```

- 默认按完成顺序返回。`ordered=True` 保持输入顺序，`raise_on_error=True` 遇单项失败即抛出异常并停止。
- `max_workers=None` 使用配置的原生线程数。多线程批处理关闭单分子内部并行。Python 后端串行运行，仅接受 `None` 或 `1`。
- **输入会先全部转为列表**，仅传入有限序列或有限生成器。`queue_size=16` 只限制结果队列。
- Windows 建议保留 `max_workers=None` 或 `1`。Open Babel 并发重建可能触发访问冲突。

### 限制每批输入数量

每批最多提交 256 条请求，将失败项写入 CSV。

```python
import csv
from itertools import islice

source = iter(requests)
with open("failed.csv", "w", encoding="utf-8", newline="") as failures:
    writer = csv.writer(failures)
    writer.writerow(["request_id", "stage", "code", "message"])
    while True:
        chunk = list(islice(source, 256))
        if not chunk:
            break
        for request, molecule, status in iter_xyz_to_rdmol_batch(chunk):
            if status is None:
                print(Chem.MolToSmiles(molecule))
            else:
                writer.writerow([request.request_id, status.stage, status.code.value, status.message])
```

## 批量获取每个结构的前 k 个候选

`iter_xyz_to_rdmol_candidates_batch` 为每个请求返回按名次排列的候选列表。

```python
from molgr import ReconstructionBatchRequest, iter_xyz_to_rdmol_candidates_batch

cucl2 = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
chloride = "1\nchloride\nCl 0 0 0\n"
requests = [
    ReconstructionBatchRequest(cucl2, 0, 2, request_id="CuCl2"),
    ReconstructionBatchRequest(chloride, -1, 1, request_id="Cl"),
]
for request, candidates, status in iter_xyz_to_rdmol_candidates_batch(
    requests, top_k=2, ordered=True
):
    if status is not None:
        print(request.request_id, status.code.value, status.message)
        continue
    print(request.request_id, len(candidates))
```

输出为 `CuCl2 2` 和 `Cl 1`。每帧只计通过后处理的不同图。无有效图时返回空列表和诊断。

C++ 默认并行搜索各帧，取出时逐名排序、后处理并去重，满 `top_k` 或候选耗尽即返回整帧。`ordered=True` 只控制帧序。启用 `return_score_details=True` 后用 `for mol, details in candidates` 读取评分。

## 多进程并行

Windows 默认 `config.cpp_backend.max_threads=1`，显式指定的 `max_workers` 优先。各平台均可用多个进程并行，每个进程只用一个线程。

将示例保存为 `.py` 文件。工作函数放在模块顶层，在 `__main__` 保护块中创建进程池。

```python
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from rdkit import Chem
from molgr.config import MolGRConfig
from molgr.interface import xyz_to_rdmol

def reconstruct(request):
    xyz, charge, multiplicity = request
    config = MolGRConfig()
    config.cpp_backend.max_threads = 1
    config.cpp_backend.enable_target_bucket_parallelism = False
    config.cpp_backend.enable_candidate_scoring_parallelism = False
    mol = xyz_to_rdmol(
        xyz, total_charge=charge, spin_multiplicity=multiplicity, config=config
    )
    return Chem.MolToSmiles(mol)

if __name__ == "__main__":
    paths = [Path("tests/data/xyz/338-S.xyz"), Path("tests/data/tmqmg/reconstruction/ABACAL.xyz")]
    requests = [(path.read_text(encoding="utf-8"), 0, 1) for path in paths]
    with ProcessPoolExecutor(max_workers=4, mp_context=mp.get_context("spawn")) as pool:
        for smiles in pool.map(reconstruct, requests):
            print(smiles)
```

- `ProcessPoolExecutor(max_workers=4)` 启动最多四个单线程进程。若进程内调用 `iter_xyz_to_rdmol_batch()`，设 `max_workers=1`。
- 用 `spawn` 独立初始化 MolGR 和 Open Babel。初始化后再 `fork`，子进程调用 MolGR 会触发 `RuntimeError`。
- 子进程写出 SMILES，保留 Pd 的平面四方立体标记。`pool.map()` 按输入顺序返回结果并传播异常。
