"""Check the registered YARP adapter against the v3.0.1 nitrate ranking."""

import pytest

from benchmarks.dataset_xyz_benchmark.run import DATASET_METHOD_IDS
from benchmarks.smiles_xyz_benchmark.methods import get_method_registry


@pytest.mark.benchmark_integration
def test_yarp_single_graph_and_ranked_prefix():
    assert "yarp" in DATASET_METHOD_IDS
    pytest.importorskip("yarp.yarpecule.lewis.lewis_structure")
    (method,) = get_method_registry(("yarp",))
    case = {
        "xyz_block": "4\nnitrate\nN 0 0 0\nO 1.24 0 0\nO -0.62 1.074 0\nO -0.62 -1.074 0\n",
        "total_charge": -1,
    }
    graphs = list(method.iter_candidates(case))
    assert [tuple(a.GetFormalCharge() for a in g.GetAtoms()) for g in graphs] == [
        (1, -1, 0, -1),
        (1, 0, -1, -1),
        (1, -1, -1, 0),
    ]
    assert [g.ToBinary() for g in method.iter_candidates(case, top_k=2)] == [
        g.ToBinary() for g in graphs[:2]
    ]
    result = method.run(case)
    assert result.status == "ok", result.error
    assert result.rdkit_mol.ToBinary() == graphs[0].ToBinary()
