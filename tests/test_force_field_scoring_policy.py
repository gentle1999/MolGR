from __future__ import annotations

import pytest
from openbabel import pybel

from molgr.fallback.utils import force_field as force_field_module
from molgr.fallback.utils.force_field import ForceFieldEvaluation


def _dummy_evaluation() -> ForceFieldEvaluation:
    return ForceFieldEvaluation(
        raw_energy=1.0,
        raw_unit="kj/mol",
        energy_kj_mol=1.0,
        atom_count=2,
        heavy_atom_count=2,
        contains_metals=False,
    )


def test_organic_force_field_evaluation_uses_fixed_uff_request(monkeypatch) -> None:
    calls = 0

    def fake_cached(context):
        nonlocal calls
        calls += 1
        return _dummy_evaluation()

    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: False)
    monkeypatch.setattr(force_field_module, "_force_field_evaluation_cached", fake_cached)

    evaluation = force_field_module.organic_force_field_evaluation(pybel.readstring("smi", "CO"))

    assert evaluation.energy_kj_mol == pytest.approx(1.0)
    assert calls == 1


def test_force_field_evaluation_uses_fixed_uff_for_organic_input(monkeypatch) -> None:
    force_field_module.force_field_evaluation_cache_clear()
    setup_attempts: list[str] = []
    setup_atom_counts: list[int] = []

    class FakeForceField:
        def __init__(self, name: str) -> None:
            self.name = name

        def Setup(self, obmol) -> bool:
            setup_attempts.append(self.name)
            setup_atom_counts.append(int(obmol.NumAtoms()))
            return self.name == "uff"

        def Energy(self) -> float:
            return 2.0

        def GetUnit(self) -> str:
            return "kj/mol"

    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: False)
    monkeypatch.setattr(
        force_field_module.ob.OBForceField,
        "FindForceField",
        lambda name: FakeForceField(name),
    )

    evaluation = force_field_module.force_field_evaluation(pybel.readstring("smi", "CO"))

    assert setup_attempts == ["uff", "uff"]
    assert setup_atom_counts[0] == 0
    assert setup_atom_counts[1] > 0
    assert evaluation.energy_kj_mol == pytest.approx(2.0)


def test_organic_force_field_evaluation_rejects_metals(monkeypatch) -> None:
    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: True)

    with pytest.raises(ValueError, match="metal-free molecules"):
        force_field_module.organic_force_field_evaluation(pybel.readstring("smi", "CO"))


def test_combined_force_field_evaluation_uses_uff_request(monkeypatch) -> None:
    calls = 0

    def fake_force_field_evaluation(omol_or_state):
        nonlocal calls
        calls += 1
        return _dummy_evaluation()

    monkeypatch.setattr(force_field_module, "force_field_evaluation", fake_force_field_evaluation)

    evaluation = force_field_module.combined_force_field_evaluation(pybel.readstring("smi", "CO"))

    assert evaluation.energy_kj_mol == pytest.approx(1.0)
    assert calls == 1


def test_force_field_evaluation_uses_raw_uff_for_metal_input(
    monkeypatch,
) -> None:
    omol = pybel.readstring(
        "xyz",
        """2
LiO
Li 0.0 0.0 0.0
O 2.0 0.0 0.0
""",
    )
    li_atom = omol.OBMol.GetAtom(1)
    o_atom = omol.OBMol.GetAtom(2)
    li_atom.SetFormalCharge(1)
    o_atom.SetFormalCharge(-1)

    monkeypatch.setattr(
        force_field_module,
        "_force_field_evaluation_cached",
        lambda context: ForceFieldEvaluation(
            raw_energy=10.0,
            raw_unit="kj/mol",
            energy_kj_mol=10.0,
            atom_count=2,
            heavy_atom_count=2,
            contains_metals=True,
        ),
    )

    evaluation = force_field_module.force_field_evaluation(omol)

    assert evaluation.energy_kj_mol == pytest.approx(10.0)


def test_selection_force_field_evaluation_uses_fixed_uff_for_metal_free_input(monkeypatch) -> None:
    calls = 0

    def fake_cached(context):
        nonlocal calls
        calls += 1
        return _dummy_evaluation()

    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: False)
    monkeypatch.setattr(force_field_module, "_force_field_evaluation_cached", fake_cached)

    evaluation = force_field_module.selection_force_field_evaluation(pybel.readstring("smi", "CO"))

    assert evaluation.energy_kj_mol == pytest.approx(1.0)
    assert calls == 1


def test_selection_force_field_evaluation_uses_fixed_uff_on_stripped_organic_part_for_metal_input(
    monkeypatch,
) -> None:
    calls = 0

    def fake_cached(context):
        nonlocal calls
        calls += 1
        return _dummy_evaluation()

    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: True)
    monkeypatch.setattr(
        force_field_module,
        "_strip_metal_atoms",
        lambda omol: pybel.readstring("smi", "CO"),
    )
    monkeypatch.setattr(force_field_module, "_force_field_evaluation_cached", fake_cached)

    evaluation = force_field_module.selection_force_field_evaluation(pybel.readstring("smi", "CO"))

    assert evaluation.energy_kj_mol == pytest.approx(1.0)
    assert calls == 1


def test_force_field_evaluation_cache_is_independent_of_config(monkeypatch) -> None:
    force_field_module.force_field_evaluation_cache_clear()
    setup_attempts = 0
    setup_atom_counts: list[int] = []

    class FakeForceField:
        def Setup(self, obmol) -> bool:
            nonlocal setup_attempts
            setup_attempts += 1
            setup_atom_counts.append(int(obmol.NumAtoms()))
            return True

        def Energy(self) -> float:
            return 2.0

        def GetUnit(self) -> str:
            return "kj/mol"

    monkeypatch.setattr(force_field_module, "_contains_metal_atoms", lambda omol: False)
    monkeypatch.setattr(
        force_field_module.ob.OBForceField,
        "FindForceField",
        lambda name: FakeForceField(),
    )

    omol = pybel.readstring("smi", "CO")
    first = force_field_module.selection_force_field_energy(omol)
    second = force_field_module.selection_force_field_energy(omol)

    assert first == second == pytest.approx(2.0)
    assert setup_attempts == 2
    assert setup_atom_counts[0] == 0
    assert setup_atom_counts[1] > 0


def test_force_field_resets_shared_uff_when_exact_setup_key_changes() -> None:
    force_field_module.force_field_evaluation_cache_clear()
    neutral = pybel.readstring("smi", "CS(C)=O")
    neutral.addh()
    force_field_module.ob.OBBuilder().Build(neutral.OBMol)

    charged = pybel.Molecule(force_field_module.ob.OBMol(neutral.OBMol))
    charged.OBMol.GetAtom(2).SetFormalCharge(-2)

    assert force_field_module._build_openbabel_setup_key(
        neutral.OBMol
    ) == force_field_module._build_openbabel_setup_key(charged.OBMol)
    assert force_field_module._build_force_field_setup_key(
        neutral.OBMol
    ) != force_field_module._build_force_field_setup_key(charged.OBMol)

    neutral_energy = force_field_module.selection_force_field_energy(neutral)
    charged_energy = force_field_module.selection_force_field_energy(charged)

    assert neutral_energy != pytest.approx(charged_energy)
    assert charged_energy == pytest.approx(380.44249055506697)


def test_setup_checks_exact_keys_only_for_possible_reuse(monkeypatch):
    ff = force_field_module
    old = pybel.readstring("smi", "CO")
    same = old.clone
    same.OBMol.GetAtom(2).SetVector(2.0, 0, 0)
    charged = same.clone
    charged.OBMol.GetAtom(2).SetFormalCharge(-1)
    keys, resets = [], []
    build = ff._build_force_field_setup_key

    def counted(mol):
        keys.append(mol)
        return build(mol)

    class Plugin:
        rebuild = True

        def IsSetupNeeded(self, mol):
            return self.rebuild

        def Setup(self, mol):
            resets.append(mol.NumAtoms())

    plugin = Plugin()
    monkeypatch.setattr(ff, "_force_field_setup_state", {})
    monkeypatch.setattr(ff, "_build_force_field_setup_key", counted)

    def prepare(mol):
        key = ff._prepare_force_field_for_setup("uff", plugin, mol)
        ff._force_field_setup_state["uff"] = (mol, key)

    prepare(old.OBMol)
    prepare(old.OBMol)
    assert resets == [0] and not keys
    plugin.rebuild = False
    prepare(same.OBMol)
    assert resets == [0] and len(keys) == 2
    prepare(charged.OBMol)
    assert resets == [0, 0] and len(keys) == 3


def test_setup_state_uses_private_graph_and_invalidates_after_failure(monkeypatch):
    ff = force_field_module
    source = pybel.readstring("smi", "CS(C)=O")
    source.addh()
    ff.ob.OBBuilder().Build(source.OBMol)
    monkeypatch.setattr(ff, "_force_field_setup_state", {})

    def evaluate():
        return ff._build_force_field_evaluation(ff.OmolForceFieldContext(source))

    original = evaluate()
    private, _ = ff._force_field_setup_state["uff"]
    source.OBMol.GetAtom(2).SetFormalCharge(-2)
    assert private.GetAtom(2).GetFormalCharge() == 0
    changed = evaluate()
    assert original.raw_energy != changed.raw_energy
    with monkeypatch.context() as mp:
        mp.setattr(ff.ob.OBForceField, "Setup", lambda self, mol: False)
        with pytest.raises(ValueError, match="setup_failed"):
            evaluate()
    assert "uff" not in ff._force_field_setup_state
    assert evaluate() == changed
    ff.force_field_evaluation_cache_clear()
    assert not ff._force_field_setup_state


@pytest.mark.parametrize("smi", ["c1ccccc1", "C=CC#N", "[2H]O[2H]", "CS(C)=O", "N.N"])
def test_working_graph_matches_eager_uff_setup(smi):
    ff = force_field_module
    mol = pybel.readstring("smi", smi)
    mol.addh()
    ff.ob.OBBuilder().Build(mol.OBMol)
    for scale in (1.0, 1.02):
        atom = mol.OBMol.GetAtom(1)
        atom.SetVector(atom.GetX() * scale, atom.GetY(), atom.GetZ())
        ctx = ff.OmolForceFieldContext(mol)
        _ = ctx.score_key
        working = mol.clone
        working.OBMol.SetAromaticPerceived(False)
        candidate = working.clone
        key = ff._build_force_field_setup_key(candidate.OBMol)
        plugin = ff.ob.OBForceField.FindForceField("uff")
        ff._reset_force_field_setup(plugin)
        assert plugin.Setup(candidate.OBMol)
        expected = plugin.Energy()
        ff.force_field_evaluation_cache_clear()
        actual = ff._build_force_field_evaluation(ctx)
        prepared, _ = ff._force_field_setup_state["uff"]
        assert ff._build_force_field_setup_key(prepared) == key
        assert actual.raw_energy.hex() == expected.hex()
        assert actual.heavy_atom_count == sum(a.atomicnum != 1 for a in mol)
