"""ARC's coordinate-to-Lewis-structure entry point."""

from __future__ import annotations

import random
from dataclasses import dataclass

import numpy as np
from arc.molecule.converter import to_rdkit_mol
from arc.species.converter import str_to_xyz
from arc.species.perceive import perceive_molecule_from_xyz
from rdkit import Chem

from benchmarks.smiles_xyz_benchmark.methods.base import BenchmarkMethod, MethodRunOutput


def _perceive(case):
    count, _comment, body = case["xyz_block"].split("\n", 2)
    xyz = str_to_xyz(body)
    if not xyz["symbols"] or len(xyz["symbols"]) != int(count):
        raise ValueError("XYZ atom count mismatch")
    return perceive_molecule_from_xyz(
        xyz, charge=case["total_charge"], multiplicity=case["total_radical_electrons"] + 1
    )


def _graph(molecule):
    return to_rdkit_mol(molecule, remove_h=False, sanitize=False, save_order=True)


# ARC's converter emits native charges, radicals and undirected bonds
# in XYZ atom order. RDKit serialization also contains irrelevant properties.
def _indexed_graph_key(mol):
    atoms = tuple(
        (a.GetAtomicNum(), a.GetFormalCharge(), a.GetNumRadicalElectrons()) for a in mol.GetAtoms()
    )
    bonds = tuple(
        sorted(
            (
                min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                int(b.GetBondType()),
            )
            for b in mol.GetBonds()
        )
    )
    return atoms, bonds


@dataclass(frozen=True)
class ARCPerceiveMethod(BenchmarkMethod):
    method_id: str = "arc_perceive"

    def iter_candidates(self, case, *, top_k):
        """Yield the perceived graph, then distinct charge-ranked resonance forms."""
        from arc.molecule.resonance import generate_resonance_structures_safely

        if top_k < 1:
            raise ValueError("top_k must be positive")
        random.seed(0)
        np.random.seed(0)
        base = _perceive(case)
        if base is None:
            return
        first = _graph(base)
        yield first
        if top_k == 1:
            return

        seen = {_indexed_graph_key(first)}
        variants = generate_resonance_structures_safely(base)
        for variant in sorted(variants or [], key=lambda m: sum(abs(a.charge) for a in m.atoms)):
            graph = _graph(variant)
            signature = _indexed_graph_key(graph)
            if signature not in seen:
                seen.add(signature)
                yield graph
                if len(seen) == top_k:
                    return

    def run(self, case):
        graph = None
        try:
            molecule = _perceive(case)
            if molecule is None:
                return MethodRunOutput(status="error", error="ARC returned no molecule")
            graph = _graph(molecule)
            graph.UpdatePropertyCache(strict=False)
            display = Chem.MolToSmiles(Chem.RemoveHs(graph, sanitize=False))
        except Exception as exc:
            return MethodRunOutput(status="error", error=repr(exc), rdkit_mol=graph)
        return MethodRunOutput(status="ok", rdkit_mol=graph, predicted_smiles=display)
