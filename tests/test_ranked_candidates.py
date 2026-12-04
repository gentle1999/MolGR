from collections import Counter
from dataclasses import asdict, is_dataclass
from pathlib import Path

import pytest

from molgr import CandidateScoreDetails, RankedCandidate
from molgr.diagnostics import ReconstructionError
from molgr.interface import xyz_to_rdmol, xyz_to_rdmol_candidates
from molgr.utils.converter import get_atom_unpaired_electrons


NITRATE = "4\n\nN 0 0 0\nO 1.24 0 0\nO -0.62 1.074 0\nO -0.62 -1.074 0\n"
PALLADIUM = (Path(__file__).parent / "data/tmqmg/reconstruction/ABAGAM.xyz").read_text()


def signature(mol):
    return (
        tuple((a.GetFormalCharge(), get_atom_unpaired_electrons(a)) for a in mol.GetAtoms()),
        tuple(
            sorted(
                (
                    min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    b.GetBondTypeAsDouble(),
                )
                for b in mol.GetBonds()
            )
        ),
    )


@pytest.mark.parametrize("backend", ["cpp", "python"])
@pytest.mark.parametrize("xyz,charge", [(PALLADIUM, 0), (NITRATE, -1)])
def test_candidates_preserve_winner_and_indexed_ligand_alternatives(backend, xyz, charge):
    mols = xyz_to_rdmol_candidates(xyz, charge, backend=backend)
    keys = [signature(mol) for mol in mols]
    assert len(set(keys)) == len(keys) > 1
    assert keys[0] == signature(xyz_to_rdmol(xyz, charge, backend=backend))
    assert [
        signature(m) for m in xyz_to_rdmol_candidates(xyz, charge, top_k=2, backend=backend)
    ] == keys[:2]
    assert max(Counter(m.GetAtomWithIdx(0).GetFormalCharge() for m in mols).values()) > 1
    for mol in mols:
        assert mol.GetNumConformers() == 1
        assert sum(a.GetFormalCharge() for a in mol.GetAtoms()) == charge
        assert sum(get_atom_unpaired_electrons(a) for a in mol.GetAtoms()) == 0


@pytest.mark.parametrize("k", [0, -1, 0.5, True])
def test_invalid_prefix(k):
    with pytest.raises(ValueError, match="top_k"):
        xyz_to_rdmol_candidates(NITRATE, -1, top_k=k)


def test_invalid_spin_is_reported_before_search():
    with pytest.raises(ReconstructionError, match="multiplicity"):
        xyz_to_rdmol_candidates(NITRATE, -1, 2)


@pytest.mark.parametrize("policy", ["raise", "return_suspicious"])
def test_rejected_outputs_do_not_count_as_candidates(monkeypatch, policy):
    from molgr.config import MolGRConfig

    def reject(*args, **kwargs):
        raise ValueError("invalid electronic assignment")

    cfg = MolGRConfig()
    cfg.interface.reconstruction_failure_policy = policy
    monkeypatch.setattr("molgr.interface.restore_stereochemistry", reject)
    assert xyz_to_rdmol_candidates(NITRATE, -1, config=cfg) == []
    assert xyz_to_rdmol_candidates(NITRATE, -1, config=cfg, return_score_details=True) == []


def test_metal_ranks_follow_repeated_selection_on_the_remaining_pool():
    # Rebuild every group from scratch each round to check the optimized ranking
    # against the ordinary two-stage selector, including ties within a metal state.
    from dataclasses import replace

    from molgr.config import MolGRConfig
    from molgr.fallback.pipeline.reconstruct_with_metals import xyz2omol_state
    from molgr.fallback.utils.metals import preparation, scoring
    from molgr.interface import _candidate_graph_key, _finalize_rdmol
    from molgr.utils.converter import pybel_to_rdmol

    cfg = MolGRConfig()
    remaining = []
    xyz2omol_state(PALLADIUM, config=cfg, _alternatives=remaining)
    expected = []
    expected_scores = []
    selection_round = 0
    ranking = scoring.MetalRankingContext()
    while remaining:
        selection_round += 1
        pool = [
            replace(state, metadata=dict(state.metadata), key_cache=dict(state.key_cache))
            for state in remaining
        ]
        per_assignment = scoring.select_ligand_alternatives(pool, config=cfg)
        winner = scoring.select_best_candidate(per_assignment, config=cfg, ranking=ranking)
        assert winner is not None
        remaining.pop(next(i for i, candidate in enumerate(pool) if candidate is winner))
        omol = winner.materialize_combined_omol(preparation.combine_metal_with_omol)
        graph = _finalize_rdmol(
            pybel_to_rdmol(omol),
            PALLADIUM,
            backend="python",
            config=cfg,
            make_dative_bonds=True,
            make_stereochemistry=True,
        )
        key = _candidate_graph_key(graph)
        if key not in expected:
            expected.append(key)
            expected_scores.append(
                (
                    selection_round,
                    winner.metadata["selection_key"],
                    winner.metadata["organic_charge_localization_reference_penalty"],
                )
            )

    for backend in ("cpp", "python"):
        graphs = xyz_to_rdmol_candidates(PALLADIUM, config=cfg, backend=backend)
        assert [_candidate_graph_key(graph) for graph in graphs] == expected

        rows = xyz_to_rdmol_candidates(
            PALLADIUM, config=cfg, backend=backend, return_score_details=True
        )
        assert [_candidate_graph_key(graph) for graph, _ in rows] == expected
        prefix = xyz_to_rdmol_candidates(
            PALLADIUM, config=cfg, backend=backend, top_k=3, return_score_details=True
        )
        assert [(signature(mol), d) for mol, d in prefix] == [
            (signature(mol), d) for mol, d in rows[:3]
        ]
        for rank, ((_, details), (raw_round, key, reference)) in enumerate(
            zip(rows, expected_scores), 1
        ):
            assert details.rank == rank
            assert details.selection_round == raw_round
            assert details.selection_key == pytest.approx(key)
            assert details.score == pytest.approx(key[-2])
            metal = details.metal_metrics
            assert metal is not None
            assert metal.organic_charge_localization_reference_penalty == pytest.approx(reference)
            assert metal.organic_charge_localization_reference_combination_index == 1
            assert metal.organic_charge_localization_reference_penalty == pytest.approx(0.78)
            assert metal.metal_discordance_count == key[0]
            assert metal.nitrosyl_geometry_penalty == key[1]
            assert metal.organic_charge_localization_margin_exceeded == key[2]
            assert details.ligand_metrics.metal_discordance_structural_count is not None


@pytest.mark.parametrize(
    "backend,converter", [("cpp", "mol_data_to_rdkit"), ("python", "pybel_to_rdmol")]
)
def test_organic_scores_follow_graph_through_conversion_and_top_k(monkeypatch, backend, converter):
    from molgr import interface

    rows = xyz_to_rdmol_candidates(NITRATE, -1, backend=backend, return_score_details=True)
    graphs = xyz_to_rdmol_candidates(NITRATE, -1, backend=backend)
    assert [signature(mol) for mol, _ in rows] == [signature(mol) for mol in graphs]
    assert len(rows) >= 2
    for _, details in rows:
        assert details.selection_key == details.organic_selection_key
        assert details.score == details.selection_key[-1]
        assert details.ligand_metrics.organic_formal_charge_absolute_sum == 3
        assert details.ligand_metrics.nitrosyl_geometry_penalty is None
        assert details.metal_metrics is None
        assert details.trace.metal_states == details.trace.metal_phase_history == ()
        assert details.trace.ligand_charge_target == -1
        assert details.trace.ligand_unpaired_electron_target == 0
        assert "metal_metrics" not in details
    assert rows[0][1]["graph_tie_break_key"] != rows[1][1]["graph_tie_break_key"]

    # Drop every copy of the first assignment before finalization. The next
    # accepted graph keeps the score and raw round recorded for that graph.
    convert = getattr(interface, converter)

    def reject_first_assignment(record):
        graph = convert(record)
        if signature(graph) == signature(rows[0][0]):
            raise ValueError("rejected assignment")
        return graph

    monkeypatch.setattr(interface, converter, reject_first_assignment)
    [(graph, details)] = xyz_to_rdmol_candidates(
        NITRATE, -1, backend=backend, top_k=1, return_score_details=True
    )
    assert signature(graph) == signature(rows[1][0])
    assert details == dict(rows[1][1], rank=1)


@pytest.mark.parametrize("backend", ["cpp", "python"])
def test_public_records_and_early_stop_count_valid_graphs(monkeypatch, backend):
    from molgr import interface, xyz_to_rdmol_candidates

    module = interface.core.pipeline.reconstruct_with_metals if backend == "cpp" else interface
    search = module.xyz2omol_candidates
    visited = []

    def trace(*args, visit, **kwargs):
        def visit_one(record):
            keep_going = visit(record)
            visited.append(keep_going)
            return keep_going

        return search(*args, visit=visit_one, **kwargs)

    monkeypatch.setattr(module, "xyz2omol_candidates", trace)
    rows = xyz_to_rdmol_candidates(PALLADIUM, backend=backend, top_k=3, return_score_details=True)
    assert len(rows) == 3 and all(isinstance(row, RankedCandidate) for row in rows)
    assert rows[2].mol is rows[2][0] and rows[2].details is rows[2][1]
    assert rows[2].details["rank"] == 3
    # Several raw ligand assignments finalize to the same graph in ABAGAM.
    rounds = rows[2].details["selection_round"]
    assert rounds > len(rows)
    assert visited == [True] * (rounds - 1) + [False]


@pytest.mark.parametrize("backend", ["cpp", "python"])
def test_each_copper_assignment_carries_its_own_typed_diagnostics(backend):
    xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
    rows = xyz_to_rdmol_candidates(xyz, 0, 2, backend=backend, return_score_details=True)
    assert len(rows) > 1
    assert RankedCandidate._fields == ("mol", "details")
    charges = set()
    for rank, row in enumerate(rows, 1):
        mol, details = row
        assert isinstance(row, RankedCandidate)
        assert isinstance(details, CandidateScoreDetails)
        assert details.rank == details["rank"] == rank
        assert details.metal_metrics is not None
        trace = details.trace
        (metal,) = trace.metal_states
        assert all(
            is_dataclass(record)
            for record in (details, details.ligand_metrics, details.metal_metrics, trace, metal)
        )
        assert trace.backend == backend
        assert trace.ligand_phase_history and trace.metal_phase_history
        assert metal.atom_index == 1
        atom = mol.GetAtomWithIdx(metal.atom_index)
        assert metal.symbol == atom.GetSymbol() == "Cu"
        assert metal.formal_charge == atom.GetFormalCharge() == -trace.ligand_charge_target
        assert metal.unpaired_electrons == get_atom_unpaired_electrons(atom)
        assert metal.unpaired_electrons + trace.ligand_unpaired_electron_target == 1
        assert asdict(details)["trace"]["metal_states"][0]["formal_charge"] == metal.formal_charge
        charges.add(metal.formal_charge)
    assert len(charges) > 1


@pytest.mark.parametrize("backend", ["cpp", "python"])
def test_nitrosyl_rank_and_charge_reference_are_independent(backend):
    from scripts.tmqmg_fixture_data import fixture

    case = fixture("DEYCUI")
    rows = xyz_to_rdmol_candidates(
        case["xyz"],
        case["charge"],
        case["multiplicity"],
        backend=backend,
        return_score_details=True,
        top_k=4,
    )
    first, second, *_ = [row.details for row in rows]
    assert len(rows) == 4
    assert first.trace.metal_states[0].formal_charge == -2
    assert second.trace.metal_states[0].formal_charge == 2
    assert first.selection_key[0] == second.selection_key[0]
    assert first.selection_key[1] == 0 < second.selection_key[1]
    assert first.selection_key[2] == 1 and second.selection_key[2] == 0
    reference = second.metal_metrics
    assert reference.combination_index != first.metal_metrics.combination_index
    for row in rows:
        metal = row.details.metal_metrics
        assert (
            metal.organic_charge_localization_reference_combination_index
            == reference.combination_index
        )
        assert metal.organic_charge_localization_reference_penalty == pytest.approx(
            reference.organic_charge_localization_penalty
        )


@pytest.mark.parametrize("backend", ["cpp", "python"])
def test_abatut_freezes_separate_charge_references_for_two_cobalt_assignments(backend):
    from scripts.tmqmg_fixture_data import fixture

    case = fixture("ABATUT")
    rows = xyz_to_rdmol_candidates(
        case["xyz"],
        case["charge"],
        case["multiplicity"],
        backend=backend,
        return_score_details=True,
        top_k=4,
    )
    assert [row.details.trace.metal_states[0].formal_charge for row in rows] == [3, 3, 1, 1]
    metrics = [row.details.metal_metrics for row in rows]
    assert [m.organic_charge_localization_reference_combination_index for m in metrics] == [
        1,
        1,
        2,
        2,
    ]
    assert [m.organic_charge_localization_reference_penalty for m in metrics] == pytest.approx(
        [1.322857, 1.322857, 0.374286, 0.374286], abs=1e-6
    )
