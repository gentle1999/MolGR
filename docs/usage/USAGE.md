# Reconstruction guides

[Documentation](../README.md) · [简体中文](USAGE.zh-CN.md)

Run file examples from the repository root with MolGR installed. For a first example, see the [338-S tutorial](../tutorials/first-reconstruction.md).

- [Process a batch or use a process pool](batches.md)
- [Inspect and retry a failed input](diagnostics.md)

## Select the backend and postprocessing

Reconstruct `ABACAL` with the Python backend, disabling coordination assignment and stereochemistry.

```python
from pathlib import Path
from molgr.interface import xyz_to_rdmol

xyz = Path("tests/data/tmqmg/reconstruction/ABACAL.xyz").read_text()
mol = xyz_to_rdmol(
    xyz, total_charge=0, spin_multiplicity=1, backend="python",
    make_dative_bonds=False, make_stereochemistry=False,
)
```

Both backends use the installed native extension. The postprocessing flags are independent of the charge and spin targets and the optional SMILES graph check.

## Compare electronic assignments for one structure

For neutral doublet CuCl₂, inspect the formal charge and unpaired electron count assigned to copper in each of the first two candidates.

```python
from molgr import xyz_to_rdmol_candidates

xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
rows = xyz_to_rdmol_candidates(xyz, total_charge=0, spin_multiplicity=2,
                               top_k=2, return_score_details=True)
for mol, details in rows:
    cu = details.trace.metal_states[0]
    print(details.rank, cu.formal_charge, cu.unpaired_electrons)
```

The rows `1 2 1` and `2 1 0` give rank, Cu formal charge and Cu unpaired-electron count. Each item is an RDKit molecule with coordinates. Set `return_score_details=True` to include scores.

`top_k` caps distinct graphs per frame. Omit it for all distinct graphs that pass post-processing within the search. The generator is single-pass. Use `next(rows, None)` for the next graph, `list(rows)` for the rest or `rows.close()` to stop early.

## Configure a call independently

```python
from pathlib import Path
from molgr.config import MolGRConfig
from molgr.interface import xyz_to_rdmol

config = MolGRConfig()
config.cpp_backend.max_threads = 1
config.cpp_backend.enable_target_bucket_parallelism = False
config.cpp_backend.enable_candidate_scoring_parallelism = False

mol = xyz_to_rdmol(
    Path("tests/data/xyz/338-S.xyz").read_text(encoding="utf-8"),
    total_charge=0,
    spin_multiplicity=1,
    config=config,
)
```

The default is the mutable global `molgr.config.CONFIG`. Pass a separate `config` to scope settings to one call. [Configuration fields](../../src/molgr/config.py) · [Batch parallelism](batches.md#process-based-parallelism)

## SMILES and explicit hydrogens

Keep the original RDKit molecule for coordinates, explicit hydrogens and electron annotations. Ordinary SMILES loses coordinates and some electron annotations.

Set `config.interface.require_smiles_roundtrip = True` to [validate SMILES](../smiles-roundtrip.md) before return. Read explicit hydrogens and localized bond orders with `molgr.mol_from_smiles()`. For RDKit aromatic bonds, pass `kekulize=False` during both reconstruction and reading.
