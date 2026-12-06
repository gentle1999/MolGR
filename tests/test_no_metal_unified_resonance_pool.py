from __future__ import annotations

from dataclasses import replace

import pytest
from openbabel import openbabel as ob
from openbabel import pybel

from molgr.config import MolGRConfig
from molgr.fallback.pipeline import reconstruct_without_metals
from molgr.fallback.state import ReconstructionState
from molgr.fallback.utils.electrons import (
    get_lone_pair_count,
    get_unpaired_electron_count,
    has_unresolved_two_electron_center,
    set_lone_pair_count,
    set_unpaired_electron_count,
    set_unresolved_two_electron_center,
)
from molgr.fallback.utils.no_metals import neighbor_radicals
from molgr.fallback.utils.no_metals import resonance as no_metal_resonance
from molgr.fallback.utils.no_metals import selection as no_metal_selection


def _oxygen_radical_pair() -> pybel.Molecule:
    obmol = ob.OBMol()
    obmol.BeginModify()
    for _ in range(2):
        atom = obmol.NewAtom()
        atom.SetAtomicNum(8)
        atom.SetFormalCharge(0)
        set_unpaired_electron_count(atom, 1)
    obmol.AddBond(1, 2, 1)
    obmol.EndModify()
    return pybel.Molecule(obmol)


def _state(omol: pybel.Molecule, *, source: str = "test") -> ReconstructionState:
    return ReconstructionState(
        omol=omol,
        given_charge=0,
        total_charge=0,
        total_radical_electrons=0,
        phase_history=("prepared_no_metal_seed",),
        metadata={"source": source},
    )


def test_ligand_topology_reuse_respects_configuration_and_graph_revision() -> None:
    benzene = pybel.readstring("smi", "c1ccccc1")
    benzene.addh()
    state = _state(benzene)
    annotate = no_metal_selection._annotate_no_metal_candidate_topology
    config = MolGRConfig()
    original = annotate(state, config=config)
    assert annotate(state, config=MolGRConfig()) is original

    config.organic_topology.aromatic_stability_benzene_score = 0.25
    rescored = annotate(state, config=config)
    assert rescored.aromatic_stability_score == pytest.approx(0.25)
    assert original.aromatic_stability_score == pytest.approx(1.0)

    set_unpaired_electron_count(benzene.OBMol.GetAtom(1), 1)
    revised = replace(state, omol_revision=state.omol_revision + 1)
    assert annotate(revised, config=config) == no_metal_selection.compute_organic_topology_metrics(
        benzene, config.organic_topology
    )
    assert annotate(revised, config=config) is not rescored


def _boron_neighbor_seed(
    given_charge: int,
    target: int,
    existing_radicals: int = 0,
    *,
    element: int = 6,
    valence: int = 4,
    reverse_bond: bool = False,
):
    mol = ob.OBMol()
    pairs = []
    for _ in range(2):
        boron = mol.NewAtom()
        boron.SetAtomicNum(5)
        boron.SetFormalCharge(-1)
        neighbor = mol.NewAtom()
        neighbor.SetAtomicNum(element)
        begin, end = boron.GetIdx(), neighbor.GetIdx()
        mol.AddBond(end if reverse_bond else begin, begin if reverse_bond else end, 2)
        pairs.append((boron.GetIdx(), neighbor.GetIdx()))
        for endpoint, ligand, count in ((boron, 9, 2), (neighbor, 1, valence - 2)):
            for _ in range(count):
                ligand_atom = mol.NewAtom()
                ligand_atom.SetAtomicNum(ligand)
                mol.AddBond(endpoint.GetIdx(), ligand_atom.GetIdx(), 1)
    if existing_radicals:
        carbon = mol.NewAtom()
        carbon.SetAtomicNum(6)
        set_unpaired_electron_count(carbon, 1)
        for _ in range(3):
            hydrogen = mol.NewAtom()
            hydrogen.SetAtomicNum(1)
            mol.AddBond(carbon.GetIdx(), hydrogen.GetIdx(), 1)
    return ReconstructionState(
        omol=pybel.Molecule(mol),
        given_charge=given_charge,
        total_charge=-2 + given_charge,
        total_radical_electrons=target,
    ), pairs


@pytest.mark.parametrize(
    "charge,target,existing_radicals,expected_changes",
    [
        (2, 2, 0, {(), (0,), (1,), (0, 1)}),
        (1, 2, 0, {(), (0,), (1,)}),
        (2, 1, 0, {(), (0,), (1,)}),
        (0, 1, 0, {()}),
        (-1, 1, 0, {()}),
        (2, 0, 0, {()}),
        (1, 1, 1, {()}),
        (1, 2, 1, {(), (0,), (1,)}),
    ],
)
def test_boron_neighbor_seed_expansion_preserves_original_and_obeys_budgets(
    charge, target, existing_radicals, expected_changes
):
    original, pairs = _boron_neighbor_seed(charge, target, existing_radicals)
    seeds = no_metal_resonance.expand_boron_neighbor_radical_seeds([original])
    assert seeds[0] is original
    assert original.given_charge == charge
    assert all(original.omol.OBMol.GetBond(b, c).GetBondOrder() == 2 for b, c in pairs)
    seen_changes = set()
    for seed in seeds:
        mol = seed.omol.OBMol
        changed = tuple(
            i for i, (b, c) in enumerate(pairs) if mol.GetBond(b, c).GetBondOrder() == 1
        )
        seen_changes.add(changed)
        assert seed.given_charge == charge - len(changed)
        assert mol.NumAtoms() == original.omol.OBMol.NumAtoms()
        assert mol.NumBonds() == original.omol.OBMol.NumBonds()
        assert sum(a.GetFormalCharge() for a in ob.OBMolAtomIter(mol)) == -2 + len(changed)
        assert sum(get_unpaired_electron_count(a) for a in ob.OBMolAtomIter(mol)) == (
            existing_radicals + len(changed)
        )
        for i, (b, c) in enumerate(pairs):
            assert mol.GetAtom(b).GetFormalCharge() == -1
            assert mol.GetAtom(c).GetFormalCharge() == int(i in changed)
            assert get_unpaired_electron_count(mol.GetAtom(b)) == int(i in changed)
            assert get_unpaired_electron_count(mol.GetAtom(c)) == 0
    assert seen_changes == expected_changes
    assert len(seeds) == len(expected_changes)
    # Running the expansion again must not duplicate already generated states.
    assert len(no_metal_resonance.expand_boron_neighbor_radical_seeds(seeds)) == len(seeds)


@pytest.mark.parametrize(
    "ineligible_state",
    ["neutral_boron", "charged_carbon", "single_bond", "radical", "lone_pair", "unresolved"],
)
def test_boron_neighbor_expansion_requires_closed_shell_anionic_double_bond(ineligible_state):
    original, pairs = _boron_neighbor_seed(2, 2)
    mol = original.omol.OBMol
    for b, c in pairs:
        boron, carbon = mol.GetAtom(b), mol.GetAtom(c)
        if ineligible_state == "neutral_boron":
            boron.SetFormalCharge(0)
        elif ineligible_state == "charged_carbon":
            carbon.SetFormalCharge(1)
        elif ineligible_state == "single_bond":
            mol.GetBond(b, c).SetBondOrder(1)
        elif ineligible_state == "radical":
            set_unpaired_electron_count(boron, 1)
        elif ineligible_state == "lone_pair":
            set_lone_pair_count(carbon, 1)
        else:
            set_unresolved_two_electron_center(carbon, True)
    assert no_metal_resonance.expand_boron_neighbor_radical_seeds([original]) == [original]


@pytest.mark.parametrize(
    "element,valence,accepted",
    [
        (6, 4, True),
        (14, 4, True),
        (32, 4, True),
        (5, 3, True),
        (7, 3, False),
        (8, 2, False),
        (15, 3, False),
        (16, 2, False),
        (16, 4, False),
        (6, 3, False),
        (26, 4, False),
    ],
)
@pytest.mark.parametrize("reverse_bond", [False, True])
def test_boron_neighbor_reduction_uses_electronic_state_not_element_identity(
    element, valence, accepted, reverse_bond
):
    original, pairs = _boron_neighbor_seed(
        1, 1, element=element, valence=valence, reverse_bond=reverse_bond
    )
    before = no_metal_resonance._candidate_key(original)
    seeds = no_metal_resonance.expand_boron_neighbor_radical_seeds([original])
    assert no_metal_resonance._candidate_key(original) == before
    assert len(seeds) == (3 if accepted else 1)
    for seed in seeds[1:]:
        assert seed.given_charge == 0
        mol = seed.omol.OBMol
        assert sum(a.GetFormalCharge() for a in ob.OBMolAtomIter(mol)) == -1
        assert sum(get_unpaired_electron_count(a) for a in ob.OBMolAtomIter(mol)) == 1
        for b, x in pairs:
            changed = mol.GetBond(b, x).GetBondOrder() == 1
            assert mol.GetAtom(b).GetFormalCharge() == -1
            assert get_unpaired_electron_count(mol.GetAtom(b)) == int(changed)
            assert mol.GetAtom(x).GetFormalCharge() == int(changed)
            assert get_unpaired_electron_count(mol.GetAtom(x)) == 0
            assert get_lone_pair_count(mol.GetAtom(x)) == 0
    if not accepted:
        # A failed local probe must also leave the caller's graph/electrons intact.
        _, charge, changed = no_metal_resonance._reduce_boron_neighbor_bond(
            original.omol, 1, 1, *pairs[0]
        )
        assert not changed
        assert charge == 1
        assert no_metal_resonance._candidate_key(original) == before


def _charge_separated_resonance(*, negative_atom_idx: int) -> ReconstructionState:
    omol = pybel.readstring("smi", "O=CO")
    obmol = omol.OBMol
    terminal_indices = (1, 3)
    positive_atom_idx = next(idx for idx in terminal_indices if idx != negative_atom_idx)
    obmol.GetAtom(negative_atom_idx).SetFormalCharge(-1)
    obmol.GetAtom(positive_atom_idx).SetFormalCharge(1)
    for bond in ob.OBMolBondIter(obmol):
        terminal_idx = (
            bond.GetEndAtomIdx() if bond.GetBeginAtomIdx() == 2 else bond.GetBeginAtomIdx()
        )
        bond.SetBondOrder(1 if terminal_idx == negative_atom_idx else 2)
    return _state(omol, source=f"negative-{negative_atom_idx}")


def test_no_metal_exact_score_ties_use_graph_key_not_enumeration_order(monkeypatch) -> None:
    lower_key = _charge_separated_resonance(negative_atom_idx=1)
    higher_key = _charge_separated_resonance(negative_atom_idx=3)
    candidates = [higher_key, lower_key]

    monkeypatch.setattr(
        reconstruct_without_metals,
        "_run_linear_preparation",
        lambda state: state,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.neighbor_radicals,
        "enumerate_neighbor_radical_seeds",
        lambda state, *, exact_discrepancy=None, _seed_keys=None: (
            [state] if exact_discrepancy == 0 else []
        ),
    )
    monkeypatch.setattr(
        reconstruct_without_metals.no_metal_resonance,
        "search_resonance_candidates",
        lambda states, **kwargs: candidates,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.selection,
        "_no_metal_candidate_selection_key",
        lambda candidate, **kwargs: (0, 0, 0.0, 0.0, 0.0, 0.0, 0, 0.0),
    )

    expected_key = no_metal_selection._no_metal_candidate_graph_tie_break_key(lower_key)
    assert expected_key < no_metal_selection._no_metal_candidate_graph_tie_break_key(higher_key)

    first = reconstruct_without_metals._run_no_metal_pipeline_from_state(lower_key)
    candidates.reverse()
    second = reconstruct_without_metals._run_no_metal_pipeline_from_state(lower_key)

    assert first is not None
    assert second is not None
    assert first.metadata["source"] == second.metadata["source"] == "negative-1"


def test_neighbor_radical_enumeration_returns_seeds_before_recovery() -> None:
    seeds = neighbor_radicals.enumerate_neighbor_radical_seeds(_state(_oxygen_radical_pair()))

    assert [seed.metadata["neighbor_radical_resolution"] for seed in seeds] == [
        "bond_order",
        "charge_separation",
        "charge_separation",
    ]
    assert [seed.metadata.get("positive_atom_idx") for seed in seeds] == [None, 1, 2]
    assert all("break_deformed_ene" not in seed.phase_history for seed in seeds)
    assert all("break_one_bond" not in seed.phase_history for seed in seeds)
    assert all("fresh_omol_charge_radical_final" not in seed.phase_history for seed in seeds)


def test_neighbor_radical_enumeration_supports_exact_charge_separation_layers() -> None:
    state = _state(_oxygen_radical_pair())

    layer_zero = neighbor_radicals.enumerate_neighbor_radical_seeds(
        state,
        exact_discrepancy=0,
    )
    layer_one = neighbor_radicals.enumerate_neighbor_radical_seeds(
        state,
        exact_discrepancy=1,
    )
    layer_two = neighbor_radicals.enumerate_neighbor_radical_seeds(
        state,
        exact_discrepancy=2,
    )

    assert [seed.metadata["neighbor_radical_resolution"] for seed in layer_zero] == ["bond_order"]
    assert [seed.metadata.get("positive_atom_idx") for seed in layer_one] == [1, 2]
    assert layer_two == []


def test_neighbor_radical_resolution_validates_before_consuming_electrons() -> None:
    omol = _oxygen_radical_pair()
    before = tuple(get_unpaired_electron_count(atom.OBAtom) for atom in omol)

    with pytest.raises(ValueError, match="positive_atom_idx"):
        neighbor_radicals._resolve_neighbor_radical_pair(
            omol,
            1,
            2,
            "charge_separation",
            3,
        )

    assert tuple(get_unpaired_electron_count(atom.OBAtom) for atom in omol) == before


def test_resonance_seed_pool_preserves_unresolved_two_electron_center() -> None:
    omol = pybel.readstring("smi", "[C]([H])[H]")
    center = omol.OBMol.GetAtom(1)
    set_unpaired_electron_count(center, 0)
    set_unresolved_two_electron_center(center, True)

    seeds = no_metal_resonance.build_resonance_seed_pool([_state(omol)])

    assert len(seeds) == 1
    center = seeds[0].omol.OBMol.GetAtom(1)
    assert (get_unpaired_electron_count(center), get_lone_pair_count(center)) == (0, 0)
    assert has_unresolved_two_electron_center(center)
    assert "assign_unresolved_two_electron_centers_for_resonance" not in seeds[0].phase_history


def test_resonance_seed_pool_preserves_charge_separated_oxygen_state(monkeypatch) -> None:
    obmol = ob.OBMol()
    oxygen = obmol.NewAtom()
    oxygen.SetAtomicNum(8)
    oxygen.SetFormalCharge(1)
    set_unpaired_electron_count(oxygen, 0)
    carbon = obmol.NewAtom()
    carbon.SetAtomicNum(6)
    carbon.SetFormalCharge(-1)
    set_unpaired_electron_count(carbon, 0)
    obmol.AddBond(1, 2, 1)

    state = _state(pybel.Molecule(obmol), source="synthetic-charge-separation")
    seeds = no_metal_resonance.build_resonance_seed_pool([state])

    assert seeds
    assert all(get_unpaired_electron_count(seed.omol.OBMol.GetAtom(1)) == 0 for seed in seeds)
    assert all(
        "refresh_electronic_labels_for_resonance" not in seed.phase_history for seed in seeds
    )

    monkeypatch.setattr(
        no_metal_resonance,
        "search_resonance_candidates",
        lambda states, **kwargs: [],
    )
    layer = reconstruct_without_metals._expand_resonance_layer(
        [state],
        traversal_policy=no_metal_resonance._default_resonance_traversal_policy(),
        config=None,
    )

    assert layer.resonance_seeds
    assert all(
        get_unpaired_electron_count(seed.omol.OBMol.GetAtom(1)) == 0
        for seed in layer.resonance_seeds
    )
    assert all(
        "refresh_electronic_labels_for_resonance" not in seed.phase_history
        for seed in layer.resonance_seeds
    )


def test_resonance_seed_pool_does_not_expand_multiple_unresolved_centers() -> None:
    omol = pybel.readstring("smi", "[C]([H])[H].[C]([H])[H]")
    for atom_idx in (1, 4):
        center = omol.OBMol.GetAtom(atom_idx)
        set_unpaired_electron_count(center, 0)
        set_unresolved_two_electron_center(center, True)

    seeds = no_metal_resonance.build_resonance_seed_pool([_state(omol)])

    assert len(seeds) == 1
    assert all(
        has_unresolved_two_electron_center(seeds[0].omol.OBMol.GetAtom(atom_idx))
        for atom_idx in (1, 4)
    )


def test_resonance_candidate_validation_resolves_new_unresolved_center(
    monkeypatch,
) -> None:
    omol = pybel.readstring("smi", "[C]([H])[H]")
    center = omol.OBMol.GetAtom(1)
    set_unpaired_electron_count(center, 0)
    set_unresolved_two_electron_center(center, True)
    state = _state(omol)

    def walk_root(root, *, visit, **kwargs):
        del kwargs
        visit(
            no_metal_resonance.resonance_utils.ResonanceSearchNode(
                root,
                no_metal_resonance.resonance_utils.build_resonance_state_key(root),
                0,
                0,
            )
        )

    monkeypatch.setattr(no_metal_resonance, "walk_radical_resonances", walk_root)
    monkeypatch.setattr(
        no_metal_resonance,
        "_score_reconstruction_candidate",
        lambda candidate, **kwargs: 0.0,
    )
    monkeypatch.setattr(
        no_metal_resonance,
        "_annotate_no_metal_candidate_topology",
        lambda candidate, **kwargs: None,
    )

    candidates = no_metal_resonance.search_resonance_candidates([state])

    assert len(candidates) == 1
    center = candidates[0].omol.OBMol.GetAtom(1)
    assert (get_unpaired_electron_count(center), get_lone_pair_count(center)) == (0, 1)
    assert not has_unresolved_two_electron_center(center)
    assert "resolve_unresolved_two_electron_centers_at_validation" in candidates[0].phase_history


def test_no_metal_pipeline_stops_after_first_valid_discrepancy_layer(monkeypatch) -> None:
    seed_state = _state(pybel.readstring("smi", "CC"), source="input")
    prepared_state = _state(pybel.readstring("smi", "CC"), source="prepared")
    branch_seeds = [
        _state(pybel.readstring("smi", "CC"), source="branch-0"),
        _state(pybel.readstring("smi", "C=C"), source="branch-1"),
    ]
    winner = branch_seeds[1]
    recorded: list[tuple[ReconstructionState, ...]] = []

    monkeypatch.setattr(
        reconstruct_without_metals,
        "_run_linear_preparation",
        lambda state: prepared_state,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.neighbor_radicals,
        "enumerate_neighbor_radical_seeds",
        lambda state, *, exact_discrepancy=None, _seed_keys=None: (
            branch_seeds if exact_discrepancy == 0 else []
        ),
    )

    def search(states, **kwargs):
        del kwargs
        recorded.append(tuple(states))
        return [winner]

    monkeypatch.setattr(
        reconstruct_without_metals.no_metal_resonance,
        "search_resonance_candidates",
        search,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.selection,
        "_score_reconstruction_candidate",
        lambda candidate, **kwargs: 0.0,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.selection,
        "_no_metal_candidate_selection_key",
        lambda candidate, **kwargs: (0.0, 0, 0.0, 0.0, 0.0, 0.0),
    )

    result = reconstruct_without_metals._run_no_metal_pipeline_from_state(seed_state)

    assert result is not None
    assert result.omol is winner.omol
    assert result.metadata["source"] == "branch-1"
    assert result.phase_history[-1] == "select_best_no_metal_candidate"
    assert recorded == [tuple(branch_seeds)]


def test_no_metal_pipeline_widens_with_one_shared_resonance_session(monkeypatch) -> None:
    seed_state = _state(pybel.readstring("smi", "CC"), source="input")
    prepared_state = _state(pybel.readstring("smi", "CC"), source="prepared")
    layer_zero = _state(pybel.readstring("smi", "CC"), source="layer-0")
    layer_one = _state(pybel.readstring("smi", "C=C"), source="layer-1")
    calls: list[tuple[int, object]] = []

    monkeypatch.setattr(
        reconstruct_without_metals,
        "_run_linear_preparation",
        lambda state: prepared_state,
    )

    def enumerate_layer(state, *, exact_discrepancy=None, _seed_keys=None):
        del state
        return [layer_zero] if exact_discrepancy == 0 else [layer_one]

    monkeypatch.setattr(
        reconstruct_without_metals.neighbor_radicals,
        "enumerate_neighbor_radical_seeds",
        enumerate_layer,
    )

    def search(states, **kwargs):
        calls.append((len(states), kwargs["session"]))
        return [] if states[0] is layer_zero else [layer_one]

    monkeypatch.setattr(
        reconstruct_without_metals.no_metal_resonance,
        "search_resonance_candidates",
        search,
    )
    monkeypatch.setattr(
        reconstruct_without_metals.selection,
        "_no_metal_candidate_selection_key",
        lambda candidate, **kwargs: (0.0, 0, 0.0, 0.0, 0.0, 0, 0.0),
    )

    result = reconstruct_without_metals._run_no_metal_pipeline_from_state(seed_state)

    assert result is not None
    assert result.metadata["source"] == "layer-1"
    assert len(calls) == 2
    assert calls[0][1] is calls[1][1]


def test_resonance_candidate_deduplication_spans_all_seeds(monkeypatch) -> None:
    first = _state(pybel.readstring("smi", "[CH3]"), source="first")
    second = _state(pybel.readstring("smi", "[CH3]"), source="second")

    def walk_resonances(omol, *, visit, **kwargs):
        del kwargs
        resonance = omol.clone
        visit(
            no_metal_resonance.resonance_utils.ResonanceSearchNode(
                resonance,
                no_metal_resonance.resonance_utils.build_resonance_state_key(resonance),
                0,
                0,
            )
        )

    monkeypatch.setattr(
        no_metal_resonance,
        "walk_radical_resonances",
        walk_resonances,
    )
    monkeypatch.setattr(
        no_metal_resonance.resonance_utils,
        "process_resonance",
        lambda omol, remaining_charge: (omol, remaining_charge, False),
    )
    monkeypatch.setattr(no_metal_resonance, "validate_omol", lambda *args: True)
    monkeypatch.setattr(
        no_metal_resonance,
        "_score_reconstruction_candidate",
        lambda candidate, **kwargs: 0.0,
    )
    monkeypatch.setattr(
        no_metal_resonance,
        "_annotate_no_metal_candidate_topology",
        lambda candidate, **kwargs: None,
    )
    monkeypatch.setattr(ReconstructionState, "score", lambda self, *args, **kwargs: 0.0)

    candidates = no_metal_resonance.search_resonance_candidates([first, second])

    assert len(candidates) == 1


def test_resonance_candidate_deduplication_spans_session_calls(monkeypatch) -> None:
    state = _state(pybel.readstring("smi", "[CH3]"))

    def walk_resonances(omol, *, visit, **kwargs):
        del kwargs
        visit(
            no_metal_resonance.resonance_utils.ResonanceSearchNode(
                omol.clone,
                no_metal_resonance.resonance_utils.build_resonance_state_key(omol),
                0,
                0,
            )
        )

    monkeypatch.setattr(no_metal_resonance, "walk_radical_resonances", walk_resonances)
    monkeypatch.setattr(no_metal_resonance, "validate_omol", lambda *args: True)
    monkeypatch.setattr(
        no_metal_resonance,
        "_score_reconstruction_candidate",
        lambda candidate, **kwargs: 0.0,
    )
    monkeypatch.setattr(
        no_metal_resonance,
        "_annotate_no_metal_candidate_topology",
        lambda candidate, **kwargs: None,
    )
    session = no_metal_resonance._ResonanceSearchSession()

    first = no_metal_resonance.search_resonance_candidates([state], session=session)
    second = no_metal_resonance.search_resonance_candidates([state], session=session)

    assert len(first) == 1
    assert second == []


def test_resonance_traversal_labels_prune_only_dominated_paths() -> None:
    state_key = (("state",), 0)
    labels = {}

    assert no_metal_resonance._register_traversal_label(labels, state_key, (2, 1))
    assert not no_metal_resonance._register_traversal_label(labels, state_key, (2, 2))
    assert no_metal_resonance._register_traversal_label(labels, state_key, (1, 2))
    assert no_metal_resonance._register_traversal_label(labels, state_key, (1, 0))
    assert labels[state_key] == [(1, 0)]


def test_deeper_search_can_expand_evaluated_parent_and_keeps_raw_indices():
    module = no_metal_resonance
    root = _state(pybel.readstring("smi", "C"))
    child = pybel.readstring("smi", "N")
    state_key = module.resonance_utils.build_resonance_state_key
    node = module.resonance_utils.ResonanceSearchNode
    evaluated = {(state_key(root.omol), root.given_charge)}
    checks = []

    def walk(omol, *, visit, **kw):
        if visit(node(omol, state_key(omol), 0)):
            visit(node(child, state_key(child), 1))

    def normalize(omol, charge):
        checks.append(omol.OBMol.GetAtom(1).GetAtomicNum())
        return omol, charge, False

    def search(state):
        return module.search_resonance_candidates(
            [state],
            evaluated=evaluated,
            walk_stage=walk,
            full_normalization_stage=normalize,
            validation_stage=lambda *args: True,
            score_stage=lambda *args, **kw: 0.0,
            topology_annotation_stage=lambda *args, **kw: None,
        )

    result = search(root)
    assert checks == [7]
    assert len(result) == 1
    assert result[0].metadata["resonance_index"] == 1
    assert result[0].metadata["resonance_raw_index"] == 1
    # A different remaining charge must allow evaluation of the same raw graph.
    checks.clear()
    assert len(search(replace(root, given_charge=1))) == 2
    assert checks == [6, 7]


def test_seed_graph_key_is_read_once_across_optional_stages(monkeypatch):
    m = no_metal_resonance
    original = _state(pybel.readstring("smi", "C"))
    clone = replace(original, omol=original.omol.clone)
    charged = replace(clone, given_charge=-1)
    key = m._candidate_key
    reads = []

    def count(s):
        reads.append(id(s))
        return key(s)

    monkeypatch.setattr(m, "_candidate_key", count)
    seeds = [original, clone, charged]
    result = m.build_resonance_seed_pool(seeds)
    assert [id(s) for s in result] == [id(original), id(charged)]
    assert reads == [id(s) for s in seeds]


def test_shared_seed_index_matches_independent_expansion_order():
    m = no_metal_resonance
    boron, _ = _boron_neighbor_seed(2, 2, 0)
    carbene = _state(pybel.readstring("smi", "[C]C=C"))
    set_unresolved_two_electron_center(carbene.omol.OBMol.GetAtom(1), True)
    seeds = [boron, carbene, boron]
    phase = "relocate_carbene_radical_for_resonance"
    reference = m.expand_resonance_seed_pool_stage(
        m.expand_boron_neighbor_radical_seeds(seeds),
        phase=phase,
        stage=m.clean_carbene_neighbor_unsaturated,
        uses_charge_budget=False,
    )
    assert any(phase in x.phase_history for x in reference)
    assert any("reduce_boron_neighbor_bond_for_radical" in x.phase_history for x in reference)

    def summarize(xs):
        return [(m._candidate_key(x), x.phase_history) for x in xs]

    assert summarize(m.build_resonance_seed_pool(seeds)) == summarize(reference)


def test_marker_indices_come_from_normalized_graph_before_validation(monkeypatch):
    m = no_metal_resonance
    state = _state(pybel.readstring("smi", "CCC"))
    set_unresolved_two_electron_center(state.omol.OBMol.GetAtom(2), True)

    def normalize(graph, q):
        for idx in (1, 2, 3):
            set_unresolved_two_electron_center(graph.OBMol.GetAtom(idx), idx != 2)
        return graph, q, True

    def validate(graph, *args):
        for idx in (1, 3):
            atom = graph.OBMol.GetAtom(idx)
            set_unresolved_two_electron_center(atom, False)
            set_unpaired_electron_count(atom, 2 if idx == 3 else 0)
        return True

    # Reading the marker while constructing the graph key is necessary.
    # The local alias was previously used for a second scan after deduplication.
    monkeypatch.setattr(
        m, "has_unresolved_two_electron_center", lambda _: pytest.fail("duplicate scan")
    )
    (candidate,) = m.search_resonance_candidates(
        [state],
        full_normalization_stage=normalize,
        validation_stage=validate,
        score_stage=lambda *a, **kw: 0.0,
        topology_annotation_stage=lambda *a, **kw: None,
    )
    assert candidate.metadata["unresolved_two_electron_singlet_centers"] == 1
    assert candidate.metadata["unresolved_two_electron_triplet_centers"] == 1


def test_metal_scoring_reuses_frozen_ligand_topology(monkeypatch) -> None:
    from molgr.fallback.utils.metals import scoring

    benzene = pybel.readstring("smi", "c1ccccc1")
    benzene.addh()
    state = _state(benzene)
    config = MolGRConfig()
    score = scoring._compute_organic_electronic_state_metrics
    original = no_metal_selection.compute_organic_topology_metrics
    calls = []

    def counted(mol, cfg):
        calls.append(mol)
        return original(mol, cfg)

    monkeypatch.setattr(no_metal_selection, "compute_organic_topology_metrics", counted)
    monkeypatch.setattr(scoring, "compute_organic_topology_metrics", counted)
    no_metal_selection._annotate_no_metal_candidate_topology(state, config=config)
    reused = score(state, config)
    assert reused.aromatic_atom_count == 6
    assert len(calls) == 1
    assert score(benzene, config) == reused
    assert len(calls) == 2
    config.organic_topology.aromatic_stability_benzene_score = 0.25
    assert score(state, config).aromatic_stability_score == pytest.approx(0.25)
    set_unpaired_electron_count(benzene.OBMol.GetAtom(1), 1)
    revised = replace(state, omol_revision=state.omol_revision + 1)
    assert score(revised, config) == score(benzene, config)
    assert len(calls) == 5


def test_normalized_pool_deduplicates_structured_graph_with_charge(monkeypatch):
    m = no_metal_resonance
    seeds = [_state(pybel.readstring("smi", x)) for x in ("C", "N", "O")]
    seeds[2] = replace(seeds[2], given_charge=-1)
    target = pybel.readstring("smi", "CO")
    normalized = m.resonance_utils.build_resonance_state_key(target)
    session = m._ResonanceSearchSession()
    monkeypatch.setattr(
        m.resonance_utils, "_format_processed_resonance_key", lambda _: pytest.fail("formatted")
    )

    def validate(graph, *args):
        # Changing the live graph must leave the saved pre-validation key intact.
        graph.OBMol.GetAtom(1).SetFormalCharge(1)
        return True

    rows = m.search_resonance_candidates(
        seeds,
        session=session,
        full_normalization_stage=lambda graph, q: (target.clone, q, True),
        validation_stage=validate,
        score_stage=lambda *a, **kw: None,
        topology_annotation_stage=lambda *a, **kw: None,
    )
    assert session.seen_processed_states == {(normalized, 0), (normalized, -1)}
    assert [s.metadata["resonance_raw_index"] for s in rows] == [0, 2]


def test_organic_min_reads_graph_only_for_tied_scores(monkeypatch):
    s = no_metal_selection
    calls = []
    graph_key = s._no_metal_candidate_graph_tie_break_key

    def count(candidate):
        calls.append(id(candidate))
        return graph_key(candidate)

    monkeypatch.setattr(s, "_no_metal_candidate_graph_tie_break_key", count)
    monkeypatch.setattr(s, "_no_metal_candidate_selection_key", lambda c, **kw: (c.given_charge,))
    higher = replace(_state(pybel.readstring("smi", "N")), given_charge=1)
    first = _state(pybel.readstring("smi", "O"))
    second = _state(pybel.readstring("smi", "C"))
    equal = replace(second, omol=second.omol.clone)
    assert s.select_best_no_metal_candidate([higher, first]) is first
    assert not calls
    assert s.select_best_no_metal_candidate([higher, first, second, equal]) is second
    assert sorted(calls) == sorted(map(id, [first, second, equal]))
    first.omol.OBMol.GetAtom(1).SetAtomicNum(5)
    assert s.select_best_no_metal_candidate([second, first]) is first


def test_deferred_graph_key_sort_and_heap_have_stable_ties(monkeypatch):
    from heapq import heapify, heappop

    s = no_metal_selection
    monkeypatch.setattr(s, "_no_metal_candidate_selection_key", lambda c, **kw: (c.given_charge,))
    states = [_state(pybel.readstring("smi", x)) for x in ("O", "CC", "O", "C", "C", "C=C")]
    states[-1] = replace(states[-1], given_charge=-1)
    expected = sorted(
        range(len(states)),
        key=lambda i: (
            states[i].given_charge,
            s._no_metal_candidate_graph_tie_break_key(states[i]),
        ),
    )
    keys = [s._deferred_ligand_keys(st, None) for st in states]
    assert sorted(range(len(states)), key=keys.__getitem__) == expected
    heap = [(key, i) for i, key in enumerate(keys)]
    heapify(heap)
    assert [heappop(heap)[1] for _ in states] == expected


def test_neighbor_terminal_keys_pass_to_first_walk_only(monkeypatch):
    n = no_metal_resonance
    r = n.resonance_utils
    keys = r._SeedGraphKeys()
    seeds = neighbor_radicals.enumerate_neighbor_radical_seeds(
        _state(_oxygen_radical_pair()), _seed_keys=keys
    )
    assert len(seeds) > 1 and len(keys) == len(seeds)
    read = r.build_resonance_state_key
    snapshot = {seed.omol: read(seed.omol) for seed in seeds}
    monkeypatch.setattr(n, "_candidate_key", lambda st: pytest.fail("reread terminal seed"))
    seeds = n.build_resonance_seed_pool(seeds, _seed_keys=keys)
    assert dict(keys) == snapshot

    def watch(m):
        # Only a private normalized copy may be read. The first traversal
        # takes its root key out of the handoff before any SMARTS can run.
        assert m not in snapshot
        return read(m)

    monkeypatch.setattr(r, "build_resonance_state_key", watch)
    n.search_resonance_candidates(seeds, _seed_keys=keys)
    assert not keys
    monkeypatch.setattr(r, "build_resonance_state_key", read)
    # The public traversal always makes a fresh observation.
    seed = seeds[0].omol
    set_lone_pair_count(seed.OBMol.GetAtom(1), 2)
    seed.OBMol.GetBond(0).SetBondOrder(3)
    observed = []
    n.walk_radical_resonances(seed, max_depth=0, visit=lambda node: observed.append(node.state_key))
    assert observed == [read(seed)] and observed[0] != snapshot[seed]


def test_seed_key_handoff_discards_unperceived_aromatic_graph():
    n = no_metal_resonance
    r = n.resonance_utils
    mol = pybel.readstring("smi", "c1ccccc1")
    keys = r._SeedGraphKeys()
    keys[mol] = r.build_resonance_state_key(mol)
    mol.OBMol.SetAromaticPerceived(False)
    assert keys.take(mol) is None
    assert not keys


@pytest.mark.parametrize("traced", [True, False])
def test_trace_and_custom_policy_use_fresh_root_keys(monkeypatch, traced):
    from contextlib import nullcontext

    from molgr.fallback.state import OmolTraceRecorder, trace_omol_state_machine

    r = no_metal_resonance.resonance_utils
    seed = _state(pybel.readstring("smi", "C"))
    keys = r._SeedGraphKeys()
    keys[seed.omol] = r.build_resonance_state_key(seed.omol)
    seen = []

    def search(seeds, **kwargs):
        seen.append(kwargs["_seed_keys"])
        return []

    policy = no_metal_resonance._default_resonance_traversal_policy() if traced else lambda c, m: m
    monkeypatch.setattr(no_metal_resonance, "search_resonance_candidates", search)
    with trace_omol_state_machine(OmolTraceRecorder()) if traced else nullcontext():
        reconstruct_without_metals._expand_resonance_layer(
            [seed], traversal_policy=policy, config=None, seed_keys=keys
        )
    assert seen == [None]


def test_recovery_rekeys_edited_graph_then_shares_only_survivors(monkeypatch):
    from molgr.fallback.utils.no_metals import recovery

    n = no_metal_resonance
    r = n.resonance_utils
    source = _state(pybel.readstring("smi", "CC"))
    original = r.build_resonance_state_key(source.omol)
    keys = r._SeedGraphKeys()

    def edit(graph, q, *args):
        graph.OBMol.GetBond(0).SetBondOrder(2)
        set_unpaired_electron_count(graph.OBMol.GetAtom(1), 1)
        return graph, q - 1, True

    restored = recovery.enumerate_bond_break_recovery_seeds(
        [source, source], _seed_keys=keys, break_stage=edit
    )
    assert len(restored) == len(keys) == 1
    survivor = restored[0]
    assert survivor.given_charge == -1 and survivor.omol is not source.omol
    fresh = r.build_resonance_state_key(survivor.omol)
    assert keys[survivor.omol] == fresh != original
    assert r.build_resonance_state_key(source.omol) == original
    monkeypatch.setattr(n, "_candidate_key", lambda state: pytest.fail("reread recovery seed"))
    assert n.build_resonance_seed_pool(restored, _seed_keys=keys) == restored
