"""The optional cell2mol dependency is represented by its public result shape."""

from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem

from benchmarks.smiles_xyz_benchmark.methods import cell2mol_v2 as adapter
from benchmarks.smiles_xyz_benchmark.methods.cell2mol_v2 import _extract_rdmol


def test_rc1_preserves_native_complex_graph_and_does_not_require_coordinates(monkeypatch):
    graph = Chem.AddHs(Chem.MolFromSmiles("N->[Cu+2]<-[Cl-]"))
    assert not graph.GetNumConformers()
    initial = Path.cwd()
    paths = []

    def get_molecule(input_path, name, input_charge, current_dir, debug):
        assert (input_charge, debug) == (1, 0)
        assert Path(input_path).read_text() == "input xyz"
        assert Path(current_dir).samefile(Path.cwd())
        assert Path.cwd() != initial
        paths.append(Path(current_dir))
        # The multi-fragment branch of XYZ parsing writes here.
        Path("Block_mol_0.xyz").write_text("fragment")
        return SimpleNamespace(rdkit_obj=graph)

    monkeypatch.setattr(adapter, "_entry_point", lambda: get_molecule)
    result = adapter.Cell2MolV2Method().run({"xyz_block": "input xyz", "total_charge": 1})
    assert result.status == "ok" and result.error is None
    assert Path.cwd() == initial and paths and not paths[0].exists()
    assert Chem.MolToSmiles(result.rdkit_mol) == result.predicted_smiles == Chem.MolToSmiles(graph)
    assert result.rdkit_mol.GetNumAtoms() == 6
    assert result.rdkit_mol.GetNumConformers() == 0
    assert result.rdkit_mol.GetAtomWithIdx(1).GetFormalCharge() == 2


def test_rc1_restores_directory_on_failure(monkeypatch):
    initial = Path.cwd()

    def fail(*args):
        assert Path.cwd() != initial
        raise RuntimeError("upstream failure")

    monkeypatch.setattr(adapter, "_entry_point", lambda: fail)
    result = adapter.Cell2MolV2Method().run({"xyz_block": "input xyz"})
    assert result.status == "error" and "upstream failure" in result.error
    assert Path.cwd() == initial


def test_rc1_rejects_old_or_modified_code_before_loading_xyz(tmp_path, monkeypatch):
    path = tmp_path / "cell2mol" / "__init__.py"
    path.parent.mkdir()
    path.write_text("")
    monkeypatch.setattr(adapter, "import_module", lambda name: SimpleNamespace(__file__=path))
    adapter._entry_point.cache_clear()
    with pytest.raises(RuntimeError, match="2.0.0-rc1"):
        adapter.provenance()


def test_rc1_rejects_missing_whole_molecule_graph():
    with pytest.raises(ValueError, match="no RDKit graph"):
        _extract_rdmol(SimpleNamespace(rdkit_obj=None, ligands=[]))


def test_failed_assignment_is_not_promoted_to_a_reconstruction():
    molecule = SimpleNamespace(error_multiple_distrib=True, rdkit_obj=Chem.MolFromSmiles("O"))
    with pytest.raises(ValueError, match="error_multiple_distrib"):
        _extract_rdmol(molecule)


def test_determine_bonds_failure_retains_graph_and_error_after_postprocessing(monkeypatch):
    from benchmarks.smiles_xyz_benchmark.methods import rdkit_determine_bonds as adapter

    def fail(mol, **kwargs):
        mol.GetAtomWithIdx(0).SetFormalCharge(2)
        raise ValueError("unsupported test metal")

    def postprocess(mol):
        assert mol.GetAtomWithIdx(0).GetFormalCharge() == 2
        return mol, Chem.MolToSmiles(mol)

    monkeypatch.setattr(adapter.rdDetermineBonds, "DetermineBonds", fail)
    monkeypatch.setattr(adapter, "finalize_rdmol_with_dative_bonds", postprocess)
    output = adapter.RDKitDetermineBondsMethod().run(
        {"xyz_block": "1\n\nFe 0 0 0\n", "total_charge": 0}
    )
    assert output.status == "error"
    assert output.rdkit_mol.GetAtomWithIdx(0).GetFormalCharge() == 2
    assert output.predicted_smiles
    assert "unsupported test metal" in output.error
    assert "postprocess_ms" in output.timing_ms_breakdown


def test_error_graph_is_compared_even_without_serialized_smiles():
    from benchmarks.dataset_xyz_benchmark.comparison import compare_output
    from benchmarks.smiles_xyz_benchmark.methods.base import MethodRunOutput

    reference = {"reference_status": "valid", "ground_truth_rdmol": Chem.MolFromSmiles("O")}
    output = MethodRunOutput(status="error", error="API failed", rdkit_mol=Chem.MolFromSmiles("O"))
    assert compare_output(reference, output)["decision"] == "equivalent"
    assert output.status == "error" and output.error == "API failed"
    assert compare_output(reference, MethodRunOutput(status="error")) == {}
    assert compare_output({**reference, "reference_status": "excluded"}, output) == {}


def test_direct_organic_exact_element_query_preserves_graph_and_coordinates():
    from rdkit.Chem import rdqueries

    mol = Chem.MolFromSmiles("[13C@H](F)(Cl)Br")
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (i, i / 2, i / 3))
    mol.AddConformer(conf)
    query = Chem.RWMol(mol)
    atom = rdqueries.AtomNumEqualsQueryAtom(6)
    atom.SetAtomicNum(6)
    source = mol.GetAtomWithIdx(0)
    atom.SetIsotope(source.GetIsotope())
    atom.SetNumExplicitHs(source.GetNumExplicitHs())
    atom.SetChiralTag(source.GetChiralTag())
    atom.SetNoImplicit(source.GetNoImplicit())
    query.ReplaceAtom(0, atom)
    result = _extract_rdmol(SimpleNamespace(rdkit_obj=query))
    assert not any(a.HasQuery() for a in result.GetAtoms())
    assert Chem.MolToSmiles(result) == Chem.MolToSmiles(mol)
    assert result.GetConformer().GetPositions() == pytest.approx(mol.GetConformer().GetPositions())
    assert query.GetAtomWithIdx(0).HasQuery()  # Leave the upstream object intact.


def test_direct_organic_ambiguous_query_is_not_fabricated_into_a_graph():
    with pytest.raises(ValueError, match="unresolved atom query"):
        _extract_rdmol(SimpleNamespace(rdkit_obj=Chem.MolFromSmarts("[C,N]")))


@pytest.mark.parametrize("name", ("smiles", "molfile"))
def test_independent_runner_checks_rc1_before_timing(tmp_path, monkeypatch, name):
    import json
    from importlib import import_module

    runner = import_module(f"benchmarks.{name}_xyz_benchmark.run")
    source = "load_smiles_csv_cases" if name == "smiles" else "load_molfile_cases"
    monkeypatch.setattr(runner, source, lambda **kwargs: [])
    monkeypatch.setattr(runner, "runtime_environment", lambda: {})
    monkeypatch.setattr(adapter, "provenance", lambda: {"tag": adapter.TAG})
    seen = []
    monkeypatch.setattr(runner, "get_method_registry", lambda ids: seen.extend(ids) or [])
    runner.run(tmp_path, tmp_path, method_id="cell2mol_v2")
    assert seen == ["cell2mol_v2"]
    info = json.loads((tmp_path / "environment.json").read_text())
    assert info["cell2mol"]["tag"] == "2.0.0-rc1"
