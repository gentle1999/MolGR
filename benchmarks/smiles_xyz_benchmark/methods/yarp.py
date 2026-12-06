"""Adapt YARP's native Lewis candidates to the shared benchmark interface."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from yarp.util.rdkit import BOND_MAP
from yarp.yarpecule.graph.adjacency import table_generator
from yarp.yarpecule.lewis.bem_score import return_formals
from yarp.yarpecule.lewis.lewis_structure import lewis_struct

from benchmarks.smiles_xyz_benchmark.methods.base import BenchmarkMethod, MethodRunOutput
from molgr.interface import _candidate_graph_key


@dataclass(frozen=True)
class YARPMethod(BenchmarkMethod):
    method_id: str = "yarp"

    def iter_candidates(self, case: dict, *, top_k: int = 10) -> Iterator[Chem.Mol]:
        """Yield up to top_k distinct explicit-H graphs in YARP's native score order.

        Takes xyz_block and total_charge. Atom indices follow the input XYZ.
        """
        if top_k < 1:
            raise ValueError("top_k must be positive")
        lines = case["xyz_block"].strip().splitlines()
        rows = [line.split() for line in lines[2:]]
        if not rows or len(rows) != int(lines[0]) or any(len(row) < 4 for row in rows):
            raise ValueError("Invalid XYZ atom count or coordinates")
        elements = [row[0].lower() for row in rows]
        coordinates = np.array([row[1:4] for row in rows], dtype=float)
        charge = case["total_charge"]
        try:
            adjacency = table_generator(elements, coordinates)
            structures = lewis_struct(adjacency, elements, charge)
        except SystemExit as exc:
            raise ValueError("YARP could not assign a Lewis structure to this XYZ") from exc
        if any(a > b for a, b in zip(structures._scores, structures._scores[1:])):
            raise ValueError("YARP returned candidates out of score order")

        bonds = list(zip(*np.nonzero(np.triu(adjacency, 1))))
        seen = set()
        for matrix in structures.bond_mats:
            charges = return_formals(matrix, elements)
            if sum(charges) != charge:
                raise ValueError("YARP candidate has inconsistent total charge")
            graph = Chem.RWMol()
            for i, element in enumerate(elements):
                atom = Chem.Atom(element.capitalize())
                atom.SetNoImplicit(True)
                atom.SetFormalCharge(int(charges[i]))
                atom.SetNumRadicalElectrons(int(matrix[i, i]) % 2)
                graph.AddAtom(atom)
            for i, j in bonds:
                # YARP represents a zero-order contact in the adjacency graph as single.
                order = int(round(matrix[i, j])) or 1
                graph.AddBond(int(i), int(j), BOND_MAP[order])
            mol = graph.GetMol()
            mol.UpdatePropertyCache(strict=False)
            key = _candidate_graph_key(mol)
            if key not in seen:
                seen.add(key)
                yield mol
                if len(seen) == top_k:
                    return

    def run(self, case: dict) -> MethodRunOutput:
        """Return the first graph for the single-graph benchmark runners."""
        mol = None
        try:
            mol = next(self.iter_candidates(case, top_k=1), None)
            if mol is None:
                return MethodRunOutput(status="error", error="YARP returned no candidates")
            display = Chem.MolToSmiles(Chem.RemoveHs(mol, sanitize=False))
        except Exception as exc:
            return MethodRunOutput(status="error", error=repr(exc), rdkit_mol=mol)
        return MethodRunOutput(status="ok", rdkit_mol=mol, predicted_smiles=display)
