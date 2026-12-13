# Process XYZ files in batches

[Documentation](../README.md) · [简体中文](batches.zh-CN.md)

Run these examples from a MolGR checkout with the package installed. Give each structure its own XYZ text, charge and multiplicity.

## Batch processing

Each item yields `(request, molecule, status)`. Success sets `status=None`. Failure returns `ReconstructionDiagnostics` in `status` and usually `None` in `molecule`. With `return_suspicious`, a flagged molecule may be returned for review.

```python
from pathlib import Path
from rdkit import Chem
from molgr import ReconstructionBatchRequest, iter_xyz_to_rdmol_batch

# Run from the repository root; each request carries its own charge and spin.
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

- Results arrive in completion order. Set `ordered=True` for input order or `raise_on_error=True` to raise and stop on failure.
- `max_workers=None` uses the configured native thread count. Multiple workers disable parallelism within a molecule. The serial Python backend accepts only `None` or `1`.
- **Inputs are materialized as a list.** Use finite sequences or generators. `queue_size=16` limits only the result queue.
- On Windows, keep `max_workers=None` or `1` unless tested locally. Concurrent Open Babel calls may trigger access violations.

### Bound the input size

Submit up to 256 requests at a time and log failures to CSV.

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

## Get the top k candidates for each structure

`iter_xyz_to_rdmol_candidates_batch` returns a ranked list for each request.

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

The output is `CuCl2 2` and `Cl 1`. Only distinct graphs passing post-processing count. A frame with no valid graphs returns an empty list and diagnostics.

C++ searches frames in parallel. On retrieval, it ranks, finalizes and deduplicates graphs until `top_k` is reached or the pool is exhausted. `ordered=True` controls frame order only. With `return_score_details=True`, unpack scores using `for mol, details in candidates`.

## Process-based parallelism

Windows defaults to `config.cpp_backend.max_threads=1`. An explicit `max_workers` overrides it. For more concurrency, run several single-threaded processes on any platform.

Save the example as a `.py` file. Define workers at module level and create the pool under the `__main__` guard.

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

- `ProcessPoolExecutor(max_workers=4)` runs up to four single-threaded processes. Set `max_workers=1` for `iter_xyz_to_rdmol_batch()` inside a worker.
- Use `spawn` to initialize MolGR and Open Babel independently. Calling MolGR in a child forked after initialization raises `RuntimeError`.
- Workers write SMILES with square-planar Pd stereochemistry. `pool.map()` returns results in input order and propagates exceptions.
