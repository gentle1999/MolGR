# Backend validation

For identical XYZ, charge, multiplicity and settings, C++ should select the same candidates as the Python reference. [Build the current source](DEVELOPMENT.md#build-prerequisites) before testing.

| What to check | What the test compares |
| --- | --- |
| Final molecular graph | The [reconstruction regression tests](../../tests/test_backend_reconstruction_regression.py) compare atoms, bonds, and coordinates with dative-bond processing both enabled and disabled. |
| Candidate generation and ranking | The [candidate parity tests](../../tests/test_cpp_python_metal_candidate_parity.py) compare candidates, scores, and the final selection so that a difference can be traced to a search stage. |
| C++ acceleration options | In the same file, `test_cpp_all_accelerations_preserve_python_final_smiles` compares accelerated output with the Python result. |

Run from the repository root. `-rs` shows skip reasons.

```bash
uv run --no-sync python -m pytest -rs tests/test_backend_reconstruction_regression.py tests/test_cpp_python_metal_candidate_parity.py
```

For comparisons against independent references, see the [benchmark protocol](../../benchmarks/dataset_xyz_benchmark/README.md).
