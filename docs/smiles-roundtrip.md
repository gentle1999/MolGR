# SMILES round-trip validation

Set `config.interface.require_smiles_roundtrip = True` to write and reread each graph with the installed RDKit. The writer’s atom mapping identifies explicit hydrogens, bond orders and dative bond directions for comparison. [简体中文](smiles-roundtrip.zh-CN.md)

## Write and read a graph

`validate_smiles_roundtrip(mol)` returns a validated SMILES string. `mol_from_smiles(text)` reads it into an RDKit molecule.

```python
from molgr import mol_from_smiles, validate_smiles_roundtrip

water = mol_from_smiles("[H]O[H]")
text = validate_smiles_roundtrip(water)
restored = mol_from_smiles(text)
print(restored.GetNumAtoms(), restored.GetNumBonds())  # 3 2
```

MolGR already returns explicit hydrogen nodes. For other molecules, expand implicit hydrogens (as in `O`) and atom-level hydrogen counts (as in `[NH]`) into separate nodes first.

## Choose a bond and stereo representation

| Option | Default | Use |
| --- | --- | --- |
| `kekulize` | `True` | Use the same setting for reconstruction, validation, and reading. `True` keeps local integer bond orders and skips aromaticity reassignment on readback. `False` uses aromatic bonds and normal RDKit aromaticity perception. Both preserve explicit hydrogen nodes. |
| `check_stereochemistry` | `False` | On `validate_smiles_roundtrip`, set this to `True` to also check mapped tetrahedral, double-bond, and supported coordination stereo labels. |
| `config.interface.require_smiles_roundtrip` | `False` | Controls automatic validation before reconstruction returns. Calling the validator directly always runs the check. |

`make_stereochemistry=True` assigns stereo labels from coordinates. Use `validate_smiles_roundtrip(mol, check_stereochemistry=True)` to check that they survive serialization.

## What survives the round trip?

| Information | What is checked |
| --- | --- |
| Atoms | Element, isotope, formal charge, explicit hydrogen nodes and counts, aromaticity, and atom-map number. Writer order can change. |
| Bonds | Endpoints, type, aromaticity, and donor→acceptor direction of dative bonds. |
| Coordinates and electronic labels | Keep the original RDKit molecule for coordinates and MolGR electronic attributes that ordinary SMILES cannot encode. RDKit-inferred radical counts are outside the default checks. |

Changed bond orders affect validation even for resonance equivalents. Use [graph equivalence](evaluator-contract.md) for independently sourced graphs.

<details class="rule" markdown="1">
<summary>Why can a metal contact appear as an ordinary bond?</summary>

To satisfy RDKit valence rules, MolGR converts some donor→metal bonds to single bonds. The donor formal charge increases by one and the metal charge decreases by one, preserving total charge. Validation uses the converted graph. [Regression tests](../tests/test_smiles_roundtrip.py)

</details>

## Diagnose a failure

Direct read or validation failures raise `molgr.SmilesRoundtripError`. `str(error)` gives the cause. For changed atom fields, `error.details` may include the one-based source index, field name and both values.

Automatic validation uses these defaults.

- Single-graph calls report `SMILES_ROUNDTRIP_FAILED` at `rdkit.smiles_roundtrip` through `ReconstructionError.diagnostics`.
- Ranked calls skip rejected graphs and continue.
- Batch calls record diagnostics in `status` and continue with the next request.

Review `suspicious_fallback` graphs separately. [Reconstruction API](reference/api.md#diagnostics-and-failure-policy) · [Implementation](../src/molgr/utils/smiles.py)
