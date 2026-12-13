"""Exercise the TMC-LewisGen adapter without an upstream checkout or ILP solver."""

import hashlib
import sys
from unittest.mock import Mock

import pytest
from rdkit import Chem

from benchmarks.dataset_xyz_benchmark.ranked import RANKED_METHOD_IDS
from benchmarks.dataset_xyz_benchmark.run import DATASET_METHOD_IDS, reconstruction_input
from benchmarks.smiles_xyz_benchmark.methods import get_method_registry, tmc_lewisgen


def test_dataset_registry_exposes_one_single_graph_method():
    assert DATASET_METHOD_IDS.count("tmc_lewisgen") == 1
    assert "tmc_lewisgen" not in RANKED_METHOD_IDS
    (method,) = get_method_registry(("tmc_lewisgen",))
    assert isinstance(method, tmc_lewisgen.TMCLewisGenMethod)
    assert not hasattr(method, "iter_candidates")


@pytest.fixture
def upstream(monkeypatch):
    module = Mock()
    module.is_TM.side_effect = lambda symbol: symbol == "Mo"
    monkeypatch.setattr(tmc_lewisgen, "engine", lambda: module)
    return module


@pytest.mark.parametrize("multiplicity", [1, 3])
def test_charge_projection_uses_final_covalent_metal_bond_orders(upstream, multiplicity):
    # The metal is second in XYZ order. The dative contact and ligand-internal
    # single bond contribute zero to the oxidation-state translation.
    symbols = ["O", "Mo", "Cl", "N", "C"]
    atoms = [(i, symbol, i, 0, 0) for i, symbol in enumerate(symbols, 1)]
    raw = [(1, 2, "O", "Mo"), (2, 3, "Mo", "Cl"), (4, 2, "N", "Mo"), (4, 5, "N", "C")]
    bonds = [(1, 2, 2), (2, 3, 1), (4, 5, 1)]
    charges = {2: 4}
    upstream.read_xyz.return_value = atoms
    upstream.connectivity.return_value = raw
    upstream.aromatic_candidate_systems.return_value = []
    upstream.solve_bond_orders.return_value = ([], {}, charges)
    upstream.apply_heterocyclic_carbene_corrections.return_value = ([], {}, charges, {})
    upstream.apply_eta_covalent_pi_corrections.return_value = (bonds, {}, charges)
    upstream.infer_dative_ml_pairs_cbc.return_value = [(2, 4)]
    raw_mol = Chem.MolFromSmiles("O=[Mo+4](Cl)<-NC")
    raw_smiles = Chem.MolToSmiles(raw_mol, canonical=False)
    upstream.ilp_to_rdkit_mol.return_value = raw_mol

    case = reconstruction_input("synthetic XYZ", 1, multiplicity)
    result = tmc_lewisgen.TMCLewisGenMethod().run(case)

    assert result.status == "ok", result.error
    upstream.solve_bond_orders.assert_called_once_with(
        atoms, raw, [], mol_charge=1, metal_adjacency_edges=raw
    )
    upstream.infer_dative_ml_pairs_cbc.assert_called_once_with(
        symbols,
        [[i, 0, 0] for i in range(1, 6)],
        bonds,
        {},
        [0, 4, 0, 0, 0],
        metal_adjacency_edges=[(0, 1, "O", "Mo"), (1, 2, "Mo", "Cl"), (3, 1, "N", "Mo")],
    )
    upstream.ilp_to_rdkit_mol.assert_called_once_with(
        atoms, bonds, charges, dative_ml_pairs=[(2, 4)], edges=raw
    )
    assert result.predicted_smiles == raw_smiles
    assert result.diagnostics == {"raw_charge": 4, "metal_bond_order_sum": 3}
    assert [a.GetFormalCharge() for a in result.rdkit_mol.GetAtoms()] == [0, 1, 0, 0, 0]
    assert result.rdkit_mol.GetBondBetweenAtoms(3, 1).GetBondType() == Chem.BondType.DATIVE


def test_nonmetal_input_keeps_ligand_charges(upstream):
    upstream.read_xyz.return_value = [(1, "Cl", 0, 0, 0)]
    upstream.connectivity.return_value = []
    upstream.solve_bond_orders.return_value = ([], {}, {1: -1})
    upstream.apply_heterocyclic_carbene_corrections.return_value = ([], {}, {1: -1}, {})
    upstream.apply_eta_covalent_pi_corrections.return_value = ([], {}, {1: -1})
    upstream.ilp_to_rdkit_mol.return_value = Chem.MolFromSmiles("[Cl-]")
    result = tmc_lewisgen.TMCLewisGenMethod().run(reconstruction_input("synthetic XYZ", -1, 1))
    assert result.status == "ok", result.error
    assert Chem.GetFormalCharge(result.rdkit_mol) == -1
    assert result.diagnostics == {"raw_charge": -1, "metal_bond_order_sum": 0}


@pytest.mark.parametrize(
    "stage, error",
    [
        ("read_xyz", ValueError("invalid coordinates")),
        ("solve_bond_orders", RuntimeError("Infeasible")),
    ],
)
def test_upstream_failure_produces_no_graph(upstream, stage, error):
    getattr(upstream, stage).side_effect = error
    result = tmc_lewisgen.TMCLewisGenMethod().run(reconstruction_input("synthetic XYZ", 0, 2))
    assert result.status == "error"
    assert result.error == str(error)
    assert result.rdkit_mol is None
    assert result.predicted_smiles is None
    upstream.ilp_to_rdkit_mol.assert_not_called()


def test_smiles_export_failure_keeps_charge_projected_graph(upstream, monkeypatch):
    mol = Chem.MolFromSmiles("[Mo+2](Cl)Cl")
    monkeypatch.setattr(tmc_lewisgen, "reconstruct", Mock(return_value=(mol, 1, 2)))
    monkeypatch.setattr(Chem, "MolToSmiles", Mock(side_effect=ValueError("cannot serialize")))
    result = tmc_lewisgen.TMCLewisGenMethod().run(reconstruction_input("synthetic XYZ", 0, 1))
    assert result.status == "error"
    assert result.error == "cannot serialize"
    assert result.predicted_smiles is None
    assert Chem.GetFormalCharge(result.rdkit_mol) == 0


def test_wrong_upstream_digest_prevents_import(tmp_path, monkeypatch):
    monkeypatch.setenv("TMC_LEWISGEN_ROOT", str(tmp_path))
    (tmp_path / "Lewis-engine-ILP.py").write_text("raise AssertionError('unexpected import')")
    with pytest.raises(ImportError, match=tmc_lewisgen.REVISION):
        tmc_lewisgen.engine.__wrapped__()


@pytest.mark.parametrize("missing", ["pulp", "cbc"])
def test_missing_solver_fails_setup_and_discards_module(tmp_path, monkeypatch, missing):
    source = b"import pulp\n"
    (tmp_path / "Lewis-engine-ILP.py").write_bytes(source)
    monkeypatch.setenv("TMC_LEWISGEN_ROOT", str(tmp_path))
    monkeypatch.setattr(
        tmc_lewisgen, "FILES", {"Lewis-engine-ILP.py": hashlib.sha256(source).hexdigest()}
    )
    monkeypatch.delitem(sys.modules, "_tmc_lewisgen_ilp", raising=False)
    pulp = None
    if missing == "cbc":
        pulp = Mock()
        pulp.PULP_CBC_CMD.return_value.available.return_value = False
    monkeypatch.setitem(sys.modules, "pulp", pulp)
    with pytest.raises(
        ImportError, match="pulp" if missing == "pulp" else "executable PuLP CBC solver"
    ):
        tmc_lewisgen.engine.__wrapped__()
    assert "_tmc_lewisgen_ilp" not in sys.modules
