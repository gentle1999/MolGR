# 批量处理 XYZ 文件

[文档目录](../README.zh-CN.md) · [English](batches.md)

在已安装 MolGR 的仓库根目录运行以下示例。为每个结构分别提供 XYZ 文本、电荷和自旋多重度。

## 批量处理

迭代器为每个输入返回 `(request, molecule, status)`。成功时，`molecule` 是重建的分子，`status` 为 `None`。失败时，`status` 是 `ReconstructionDiagnostics` 诊断对象，`molecule` 通常为 `None`。启用 `return_suspicious` 后，`molecule` 也可能是带有待审核标记的分子。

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

- 默认按完成顺序返回；`ordered=True` 保持输入顺序，`raise_on_error=True` 在单项失败时抛出异常并停止迭代。
- `max_workers=None` 按配置选择原生 worker 数量，`queue_size=16` 控制结果队列。多个 worker 会关闭单分子内部并行，避免嵌套线程池。Python 后端保持串行，`max_workers` 只接受 `None` 或 `1`。
- **结果流式返回，但输入会先全部转为列表。** 支持有限生成器；大数据集应分块提交。`queue_size` 不限制输入占用的内存。
- Windows 默认使用一个原生线程。未经本地工作负载验证，请保持该默认值，并使用 `max_workers=None` 或 `1`；Open Babel 并发重建可能触发原生 access violation。

### 限制每批输入数量

处理大型有限输入时，可以逐块读取请求。下面的循环每批最多提交 256 条，并在失败时保留对应的请求。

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

使用 `iter_xyz_to_rdmol_candidates_batch`，为每个请求取得按 MolGR 判据排序的 RDKit 分子列表。下面的批次同时包含铜配合物和氯离子。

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

预期输出为 `CuCl2 2` 和 `Cl 1`。每个结构独立计数，重复或未通过后处理的图会跳过。有些结构只有一个有效候选。若一张有效图都没有，返回空列表和该请求的诊断。

默认使用 C++ 工作池并行搜索各帧的候选池。取出一帧时逐名完成排序、RDKit 后处理和去重，凑满 `top_k` 或候选耗尽后交付整帧列表。上例中的 `ordered=True` 控制帧的返回顺序。需要逐名诊断时，传入 `return_score_details=True`，按 `for mol, details in candidates` 解包。

## 多进程并行

Windows 下 `config.cpp_backend.max_threads` 默认为 `1`，并非强制上限；显式传入批处理 `max_workers` 会优先于该配置。在 Windows、Linux 和 macOS 上，都可以通过多个进程并行处理，同时让每个进程内的 MolGR 保持单线程。

将以下代码保存为 `.py` 文件后运行。worker 函数需要定义在模块顶层，创建进程池的代码必须放在 `__main__` 保护块内。将示例请求替换为实际 XYZ 输入及各自的电荷、多重度。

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

示例在子进程中生成 SMILES，再将字符串传回主进程，保留 RDKit 写出的 Pd 方平面立体标记。这里 `ProcessPoolExecutor(max_workers=4)` 控制的是**进程数**。每个进程一次重建一个分子，并关闭内部并行。如果在 worker 中改用 `iter_xyz_to_rdmol_batch()`，也应显式设置其 `max_workers=1`。使用 `spawn` 让每个进程独立初始化 MolGR/Open Babel 状态；MolGR 会拒绝在初始化后通过 fork 创建的子进程中继续调用。`pool.map()` 按输入顺序返回结果，并向调用方传播重建异常。
