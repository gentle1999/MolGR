# Diagnose a failed reconstruction

[Documentation](../README.md) · [简体中文](diagnostics.zh-CN.md)

Single-molecule reconstruction raises `ReconstructionError` on validation, search, backend or post-processing failures. Read the cause from `exc.diagnostics`.

```python
from molgr import ReconstructionError
from molgr.interface import xyz_to_rdmol

try:
    # One electron cannot have singlet multiplicity.
    xyz_to_rdmol("1\nhydrogen\nH 0 0 0\n", spin_multiplicity=1)
except ReconstructionError as exc:
    print(exc.diagnostics.code.value)
    print(exc.diagnostics.stage)
```

```text
INVALID_ELECTRONIC_TARGET
input.electronic_state
```

Neutral hydrogen has one electron. Retry with `spin_multiplicity=2`. For batches, check the failed item’s `status` and original request first.

With `config.interface.reconstruction_failure_policy = "return_suspicious"`, reconstruction failures may return the initial Open Babel graph. Review graphs marked `_MolGRReconstructionStatus="suspicious_fallback"`. Batch `status` remains non-`None`. Invalid input still raises. [Diagnostic fields](../../src/molgr/diagnostics.py)

[Diagnostic codes and failure policy](../reference/api.md#diagnostics-and-failure-policy)
