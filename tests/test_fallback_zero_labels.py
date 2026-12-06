"""Ownership and live Open Babel reads at the Python ligand-search boundary."""

import pytest
from openbabel import openbabel as ob
from openbabel import pybel

from molgr.config import MolGRConfig
from molgr.fallback.pipeline import reconstruct_with_metals as metal
from molgr.fallback.pipeline import reconstruct_without_metals as organic
from molgr.fallback.state import OmolTraceRecorder, trace_omol_state_machine
from molgr.fallback.utils import electrons as el
from molgr.fallback.utils.ob_graph import indexed_atoms, indexed_bonds, mol_atoms, mol_bonds


WATER = "3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
LABELS = (
    (el.UNPAIRED_ELECTRON_COUNT_PROP, el.get_unpaired_electron_count),
    (el.LONE_PAIR_COUNT_PROP, el.get_lone_pair_count),
    (el.UNRESOLVED_TWO_ELECTRON_CENTER_PROP, el.has_unresolved_two_electron_center),
)


def assert_initialized(graph):
    assert graph.OBMol.NumAtoms() == 3
    for atom in indexed_atoms(graph.OBMol):
        for prop, _ in LABELS:
            assert atom.HasData(prop)
        assert not atom.HasData("_molgr_trial_zero")


def add_data(atom, prop, value):
    label = ob.OBPairData()
    label.SetAttribute(prop)
    label.SetValue(str(value))
    atom.CloneData(label)


@pytest.mark.parametrize("prop,read", LABELS)
def test_private_zero_compaction_uses_live_data_and_preserves_clone_edits(prop, read):
    seed = organic.preparation._seed_omol_from_xyz(WATER)
    mol = seed.OBMol
    add_data(mol.GetAtom(1), "user_field", "original")
    add_data(mol.GetAtom(2), "annotation", "keep")
    el.set_lone_pair_count(mol.GetAtom(2), 2)
    assert el._compact_zero_labels(mol)
    assert not mol.GetAtom(1).HasData(prop)
    assert all(mol.GetAtom(2).HasData(name) for name, _ in LABELS)
    copy = seed.clone
    atom = copy.OBMol.GetAtom(1)
    assert read(atom) == 0
    add_data(atom, prop, 1)
    assert read(atom) == 1
    ob.toPairData(atom.GetData(prop)).SetValue("0")
    assert read(atom) == 0
    atom.DeleteData(prop)
    assert read(atom) == 0
    add_data(atom, prop, 1)
    el._restore_zero_labels(copy.OBMol)
    el._restore_zero_labels(copy.OBMol)
    assert read(atom) == 1
    assert atom.GetData("user_field").GetValue() == "original"
    assert copy.OBMol.GetAtom(2).GetData("annotation").GetValue() == "keep"
    assert el.get_lone_pair_count(copy.OBMol.GetAtom(2)) == 2
    assert_initialized(copy)
    assert not mol.GetAtom(1).HasData(prop)


def test_private_ligand_search_preserves_caller_and_materializes_entire_pool(monkeypatch):
    seed = organic.preparation._seed_omol_from_xyz(WATER)
    source = seed.OBMol.GetAtom(1)
    prop = LABELS[0][0]
    source.DeleteData(prop)
    el.set_lone_pair_count(source, 2)
    calls = []
    compact = organic._compact_zero_labels

    def record(mol):
        done = compact(mol)
        calls.append(done)
        return done

    monkeypatch.setattr(organic, "_compact_zero_labels", record)
    pool = []
    winner = organic._seed_omol_to_omol_no_metal_state(seed, candidate_pool=pool)
    assert winner and pool and calls == [True]
    assert not source.HasData(prop)
    assert el.get_lone_pair_count(source) == 2
    for state in [winner, *pool]:
        assert_initialized(state.omol)


def test_step_traces_and_caller_owned_states_keep_explicit_labels(monkeypatch):
    monkeypatch.setattr(organic, "_compact_zero_labels", lambda _: pytest.fail("not private"))
    recorder = OmolTraceRecorder()
    with trace_omol_state_machine(recorder):
        assert organic.xyz_to_omol_no_metal_state(WATER, candidate_pool=[])
    assert recorder.records
    for row in recorder.records.values():
        assert_initialized(row["omol"])
    state = organic.preparation._seed_state(WATER, 0, 0)
    assert organic._run_no_metal_pipeline_from_state(state)
    assert_initialized(state.omol)


@pytest.mark.parametrize("mode", ("single", "state", "list", "stream", "visit"))
def test_raw_exports_are_fully_labelled_and_allow_direct_edits(mode):
    config = MolGRConfig()
    if mode == "single":
        graphs = [metal.xyz2omol(WATER, config=config)]
    elif mode == "state":
        graphs = [metal.xyz2omol_state(WATER, config=config).no_metal_state.omol]
    elif mode == "visit":
        graphs = []

        def visit(g):
            assert_initialized(g)
            graphs.append(g)
            return False

        metal.xyz2omol_candidates(WATER, 0, 0, config=config, visit=visit)
    else:
        graphs = list(
            metal.xyz2omol_candidates(WATER, 0, 0, config=config, stream=mode == "stream")
        )
    assert graphs
    for graph in graphs:
        assert_initialized(graph)
        atom = graph.OBMol.GetAtom(1)
        for prop, read in LABELS:
            ob.toPairData(atom.GetData(prop)).SetValue("1")
            assert read(atom) == 1
            atom.DeleteData(prop)
            assert read(atom) == 0
            assert not atom.HasData(prop)
            add_data(atom, prop, 1)
            assert read(atom) == 1


def test_index_iteration_matches_openbabel_after_membership_changes():
    mol = pybel.readstring("smi", "C1CCC1O").OBMol
    mol.DeleteBond(mol.GetBond(1))
    mol.DeleteAtom(mol.GetAtom(1))
    mol.NewAtom().SetAtomicNum(7)
    mol.AddBond(1, mol.NumAtoms(), 2)
    assert [a.GetId() for a in indexed_atoms(mol)] == [a.GetId() for a in mol_atoms(mol)]
    assert [b.GetId() for b in indexed_bonds(mol)] == [b.GetId() for b in mol_bonds(mol)]


@pytest.mark.parametrize("offset", range(3))
def test_resonance_key_reads_empty_and_directly_edited_data(offset):
    from molgr.fallback.utils.resonance import build_resonance_state_key

    mol = pybel.Molecule(ob.OBMol())
    atom = mol.OBMol.NewAtom()
    atom.SetAtomicNum(6)
    prop = LABELS[offset][0]
    assert atom.DataSize() == 0
    empty = build_resonance_state_key(mol)
    assert empty[0][0][2:5] == (0, 0, False)
    add_data(atom, "other", 1)
    assert build_resonance_state_key(mol) == empty
    atom.DeleteData("other")
    add_data(atom, prop, 1)
    assert build_resonance_state_key(mol)[0][0][2 + offset] == 1
    ob.toPairData(atom.GetData(prop)).SetValue("bad")
    assert build_resonance_state_key(mol) == empty
    ob.toPairData(atom.GetData(prop)).SetValue("1")
    assert build_resonance_state_key(mol) != empty
    atom.DeleteData(prop)
    assert build_resonance_state_key(mol) == empty
