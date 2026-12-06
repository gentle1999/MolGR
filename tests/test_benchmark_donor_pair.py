import pytest
from rdkit import Chem

from benchmarks.dataset_xyz_benchmark.donor_pair import compare_with_donor_pairs
from molgr.utils.converter import (
    LONE_PAIR_COUNT_PROP,
    UNPAIRED_ELECTRON_COUNT_PROP,
    UNRESOLVED_TWO_ELECTRON_CENTER_PROP,
)
from molgr.utils.equivalence import EquivalenceDecision


def donor_graph(bound, donor="N", hydrogens=1):
    mol = Chem.RWMol()
    for symbol in ["Co", donor] + ["H"] * hydrogens:
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
    for j in range(hydrogens):
        mol.AddBond(1, 2 + j, Chem.BondType.SINGLE)
    if bound:
        mol.AddBond(0, 1, Chem.BondType.DOUBLE)
    atom = mol.GetAtomWithIdx(1)
    atom.SetIntProp(UNPAIRED_ELECTRON_COUNT_PROP, 0)
    atom.SetIntProp(LONE_PAIR_COUNT_PROP, 0 if bound else 1)
    atom.SetBoolProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP, False)
    mol.UpdatePropertyCache(strict=False)
    return mol.GetMol()


@pytest.mark.parametrize("reverse", [True, False])
@pytest.mark.parametrize("donor,hydrogens", [("N", 1), ("Si", 2), ("P", 1)])
def test_equivalence_requires_one_mapped_donor_pair(reverse, donor, hydrogens):
    bound = donor_graph(True, donor, hydrogens)
    free = donor_graph(False, donor, hydrogens)
    order = list(reversed(range(free.GetNumAtoms())))
    free = Chem.RenumberAtoms(free, order)
    left, right = (free, bound) if reverse else (bound, free)
    before = [m.ToBinary(Chem.PropertyPickleOptions.AllProps) for m in (left, right)]
    result = compare_with_donor_pairs(left, right, max_resonance=5000)
    assert result.original.decision == EquivalenceDecision.INCONCLUSIVE
    assert result.proof is not None and result.proof.equivalent
    pair = (1, order.index(1))
    assert result.donor_mapping == (pair[::-1] if reverse else pair,)
    assert before == [m.ToBinary(Chem.PropertyPickleOptions.AllProps) for m in (left, right)]


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("change", ["triplet", "unknown", "unresolved", "no_pair", "charge"])
def test_distinct_or_unspecified_electronic_states_supply_no_new_proof(change, reverse):
    bound, free = donor_graph(True), donor_graph(False)
    donor = free.GetAtomWithIdx(1)
    if change == "triplet":
        donor.SetNumRadicalElectrons(2)
        donor.SetIntProp(UNPAIRED_ELECTRON_COUNT_PROP, 2)
        donor.SetIntProp(LONE_PAIR_COUNT_PROP, 0)
    elif change == "unknown":
        donor.ClearProp(LONE_PAIR_COUNT_PROP)
    elif change == "unresolved":
        donor.SetBoolProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP, True)
    elif change == "no_pair":
        donor.SetIntProp(LONE_PAIR_COUNT_PROP, 0)
    else:
        free.GetAtomWithIdx(0).SetFormalCharge(1)
        donor.SetFormalCharge(-1)
    left, right = (free, bound) if reverse else (bound, free)
    result = compare_with_donor_pairs(left, right, max_resonance=5000)
    assert result.proof is None
    assert result.decision != EquivalenceDecision.EQUIVALENT
    if change == "triplet":
        assert result.original.equivalent
        assert result.decision == EquivalenceDecision.INCONCLUSIVE
    if change == "charge":
        assert result.decision == EquivalenceDecision.NOT_EQUIVALENT


def test_lone_pair_on_an_unrelated_nitrogen_cannot_supply_the_proof():
    bound, free = (Chem.RWMol(donor_graph(x)) for x in (True, False))
    # An F substituent distinguishes the second site from the N-H donor.
    for graph in (bound, free):
        for symbol in ("N", "F"):
            atom = Chem.Atom(symbol)
            atom.SetNoImplicit(True)
            graph.AddAtom(atom)
        graph.AddBond(3, 4, Chem.BondType.SINGLE)
        graph.UpdatePropertyCache(strict=False)
    free.GetAtomWithIdx(1).ClearProp(LONE_PAIR_COUNT_PROP)
    other = free.GetAtomWithIdx(3)
    other.SetIntProp(UNPAIRED_ELECTRON_COUNT_PROP, 0)
    other.SetIntProp(LONE_PAIR_COUNT_PROP, 1)
    other.SetBoolProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP, False)
    assert compare_with_donor_pairs(bound, free, max_resonance=5000).proof is None


def test_one_sided_missing_metadata_on_identical_bonds_keeps_identity():
    annotated, unknown = donor_graph(True), donor_graph(True)
    atom = unknown.GetAtomWithIdx(1)
    for prop in (
        UNPAIRED_ELECTRON_COUNT_PROP,
        LONE_PAIR_COUNT_PROP,
        UNRESOLVED_TWO_ELECTRON_CENTER_PROP,
    ):
        atom.ClearProp(prop)
    assert (
        compare_with_donor_pairs(annotated, unknown, max_resonance=5000).decision
        == EquivalenceDecision.EQUIVALENT
    )


def test_benchmark_entry_point_preserves_the_published_policy_and_exposes_the_proof():
    from benchmarks.dataset_xyz_benchmark.comparison import compare_output
    from benchmarks.smiles_xyz_benchmark.methods.base import MethodRunOutput

    ref = {"reference_status": "valid", "ground_truth_rdmol": donor_graph(True)}
    candidate = MethodRunOutput(status="ok", rdkit_mol=donor_graph(False))
    assert compare_output(ref, candidate)["decision"] == "inconclusive"
    revised = compare_output(ref, candidate, use_mapped_donor_pairs=True)
    assert revised["original_decision"] == "inconclusive"
    assert revised["decision"] == "equivalent"
    assert revised["donor_mapping"] == ((1, 1),)
    with pytest.raises(ValueError, match="stereo-free"):
        compare_output(ref, candidate, use_mapped_donor_pairs=True, use_chirality=True)
