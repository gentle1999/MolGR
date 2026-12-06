"""Experimental, mapped donor-pair proof for the stereo-free ligand-graph benchmark."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from rdkit import Chem

from molgr.fallback.utils.consts import NON_METAL_DICT
from molgr.utils.converter import (
    LONE_PAIR_COUNT_PROP,
    UNPAIRED_ELECTRON_COUNT_PROP,
    UNRESOLVED_TWO_ELECTRON_CENTER_PROP,
)
from molgr.utils.equivalence import EquivalenceDecision, EquivalenceResult, evaluate_equivalence


@dataclass(frozen=True)
class DonorPairComparison:
    """Frozen score, optional new proof, and paired donor indices (left, right; zero-based)."""

    original: EquivalenceResult
    decision: EquivalenceDecision
    proof: EquivalenceResult | None = None
    donor_mapping: tuple[tuple[int, int], ...] = ()

    @property
    def reason(self) -> str:
        if self.proof is not None:
            return f"Mapped donor-pair projection. {self.proof.reason}"
        if self.decision != self.original.decision:
            return "Every topology mapping pairs a bound closed-shell donor with an explicitly open-shell center."
        return self.original.reason


def _donors(mol):
    """Find neutral, explicitly resolved centers in bound and free donor representations."""
    bound = {}
    free = set()
    triplet = set()
    for atom in mol.GetAtoms():
        element = NON_METAL_DICT.get(atom.GetAtomicNum())
        if element is None or atom.GetFormalCharge():
            continue
        # Missing or malformed fields provide no evidence about the spin coupling.
        if not all(
            atom.HasProp(p)
            for p in (
                UNPAIRED_ELECTRON_COUNT_PROP,
                UNRESOLVED_TWO_ELECTRON_CENTER_PROP,
                LONE_PAIR_COUNT_PROP,
            )
        ):
            continue
        if atom.GetProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP).lower() not in ("0", "false"):
            continue
        neighbors = list(atom.GetBonds())
        metal = [b for b in neighbors if b.GetOtherAtom(atom).GetAtomicNum() not in NON_METAL_DICT]
        ligand = [b for b in neighbors if b.GetOtherAtom(atom).GetAtomicNum() in NON_METAL_DICT]
        if any(
            b.GetBondType()
            not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
            or b.GetIsAromatic()
            for b in ligand
        ):
            continue
        valence = atom.GetTotalNumHs() + sum(b.GetBondTypeAsDouble() for b in ligand)
        if valence <= 0 or valence + 2 != element.default_valence:
            continue
        i = atom.GetIdx()
        pairs = atom.GetProp(LONE_PAIR_COUNT_PROP)
        unpaired = atom.GetNumRadicalElectrons()
        if atom.GetProp(UNPAIRED_ELECTRON_COUNT_PROP) != str(unpaired):
            continue
        detached = not metal or (
            len(metal) == 1
            and metal[0].GetBondType() == Chem.BondType.DATIVE
            and metal[0].GetBeginAtomIdx() == i
        )
        if detached and pairs == "0" and unpaired == 2:
            triplet.add(i)
        elif detached and pairs == "1" and unpaired == 0:
            free.add(i)
        elif (
            len(metal) == 1
            and metal[0].GetBondType() == Chem.BondType.DOUBLE
            and pairs == "0"
            and unpaired == 0
        ):
            bound[i] = metal[0].GetOtherAtomIdx(i)
    return bound, free, triplet


def _local_labels(mol):
    """Labels invariant under projected topology mappings, including implicit H as neighbors."""
    labels = []
    for atom in mol.GetAtoms():
        neighbors = [(1, 0)] * atom.GetTotalNumHs()
        for other in atom.GetNeighbors():
            if other.GetAtomicNum() in NON_METAL_DICT and atom.GetAtomicNum() in NON_METAL_DICT:
                neighbors.append((other.GetAtomicNum(), other.GetIsotope()))
        labels.append((atom.GetAtomicNum(), atom.GetIsotope(), tuple(sorted(neighbors))))
    return labels


def _forced_spin_conflict(bound, bound_labels, triplets, free_labels):
    # Within a topology class of size n, B bound sites and T explicit open-shell
    # sites must overlap under every bijection when B + T > n.
    population = Counter(free_labels)
    source_population = Counter(bound_labels)
    open_shell = Counter(free_labels[j] for j in triplets)
    return any(
        open_shell[key] > 0
        and source_population[key] == population[key]
        and count + open_shell[key] > population[key]
        for key, count in Counter(bound_labels[i] for i in bound).items()
    )


def _return_pairs(mol, bound):
    if not bound:
        return mol
    copy = Chem.RWMol(mol)
    for donor, metal in bound.items():
        atom = copy.GetAtomWithIdx(donor)
        # Freeze attached H counts before lowering the explicit valence.
        for idx in (donor, metal):
            a = copy.GetAtomWithIdx(idx)
            a.SetNumExplicitHs(a.GetTotalNumHs())
            a.SetNoImplicit(True)
        copy.RemoveBond(donor, metal)
        atom.SetIntProp(LONE_PAIR_COUNT_PROP, 1)
    copy.UpdatePropertyCache(strict=False)
    return copy


def compare_with_donor_pairs(left, right, *, max_resonance):
    """Try an additional proof when the ligand-component radical check is undecided.

    Use native reference and candidate RDKit graphs, in either order. The benchmark
    ignores stereo and metal coordination. An explicitly bound donor must map to an
    explicitly free pair, or to a projected bound donor on the opposite graph.
    A legacy match requiring a closed bound center to map to an explicit open-shell
    center under every possible topology mapping is reported as inconclusive.
    Charge and spin labels are retained. Missing evidence keeps the original verdict.
    The original comparison must have stopped before atom mapping or resonance
    enumeration, so the projected proof uses the same search budget.
    """
    options = {
        "use_chirality": False,
        "ignore_metal_coordination_bonds": True,
        "max_resonance": max_resonance,
    }
    original = evaluate_equivalence(left, right, **options)
    result = DonorPairComparison(original, original.decision)
    if original.equivalent:
        # A witness of the legacy bond-cleavage convention may introduce two
        # radicals even though the recorded bound donor is closed shell.
        lb, _, lt = _donors(left)
        rb, _, rt = _donors(right)
        if (lb and rt) or (rb and lt):
            la, ra = _local_labels(left), _local_labels(right)
            if _forced_spin_conflict(lb, la, rt, ra) or _forced_spin_conflict(rb, ra, lt, la):
                return DonorPairComparison(original, EquivalenceDecision.INCONCLUSIVE)
        return result
    if (
        original.decision != EquivalenceDecision.INCONCLUSIVE
        or original.reason
        != "Covalent-component radicals differ and no supported carbene normalization applies."
        or original.native_stats.get("mapping_nodes") != 0
        or original.bounded_search is None
        or original.bounded_search.attempted
    ):
        return result
    lb, lf, _ = _donors(left)
    rb, rf, _ = _donors(right)
    if not ((lb and rf) or (rb and lf)):
        return result
    proof = evaluate_equivalence(_return_pairs(left, lb), _return_pairs(right, rb), **options)
    if not proof.equivalent:
        return result
    donors = []
    for i, j in enumerate(proof.atom_mapping):
        if i in lb or j in rb:
            if not (i in lb or i in lf) or not (j in rb or j in rf):
                return result
            if i in lf or j in rf:
                donors.append((i, j))
    return DonorPairComparison(original, proof.decision, proof, tuple(donors)) if donors else result
