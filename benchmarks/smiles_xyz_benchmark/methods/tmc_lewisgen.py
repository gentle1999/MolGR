"""Single-graph adapter for the published TMC-LewisGen ILP engine."""

from __future__ import annotations

import hashlib
import importlib.util
import os
import sys
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from rdkit import Chem

from benchmarks.smiles_xyz_benchmark.methods.base import BenchmarkMethod, MethodRunOutput


REVISION = "82e41b51ef7f9150289fd718532e6b0b8d1fdab2"
FILES = {
    "Lewis-engine-ILP.py": "36d530b769bba3f96fa40ba22a8a143badbf5005f7a4407e1f1a21eda71f87aa",
    "ccdc_covalent_radii.json": "b508e311d70c834be17e6cf1b5138f490ea23ffb717f6b3994d020392af2ad73",
    "tm_nonmetal_bond_limits.json": "1f622ff5d7f9242b588a0549dc3ec1c218f3f5fe02ac92d1f41c9553aa6606f1",
}
DEFAULT_ROOT = Path(__file__).resolve().parents[3] / ".local/upstream/TMC-Lewis-Structure"


@lru_cache(maxsize=1)
def engine():
    """Check upstream artifacts once per worker, before the measured calls."""
    root = Path(os.environ.get("TMC_LEWISGEN_ROOT", DEFAULT_ROOT)).resolve()
    for name, digest in FILES.items():
        path = root / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ImportError(f"Expected {path} from TMC-Lewis-Structure {REVISION}")
    spec = importlib.util.spec_from_file_location("_tmc_lewisgen_ilp", root / "Lewis-engine-ILP.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # The engine uses sys.modules[__name__] internally.
    try:
        spec.loader.exec_module(module)
        if not module.pulp.PULP_CBC_CMD(msg=False).available():
            raise ImportError("TMC-LewisGen requires an executable PuLP CBC solver")
    except Exception:
        sys.modules.pop(spec.name, None)
        raise
    return module


def provenance():
    module = engine()
    cbc = Path(module.pulp.PULP_CBC_CMD(msg=False).path)
    return {
        "revision": REVISION,
        "files": FILES,
        "pulp": module.pulp.__version__,
        "cbc_sha256": hashlib.sha256(cbc.read_bytes()).hexdigest(),
        "inputs": ["xyz", "total_charge"],
        "metal_charge": "ILP oxidation state minus summed covalent M-L bond orders (Eq. S17)",
        "predicted_smiles": "upstream graph before oxidation-state translation",
    }


def reconstruct(module, atoms, charge):
    """Follow upstream main() through its RDKit export, omitting printed reports."""
    raw = module.connectivity(atoms)
    aromatic = module.aromatic_candidate_systems(atoms, raw)
    bonds, lp, fc = module.solve_bond_orders(
        atoms, raw, aromatic, mol_charge=charge, metal_adjacency_edges=raw
    )
    bonds, lp, fc, _ = module.apply_heterocyclic_carbene_corrections(
        atoms, bonds, lp, fc, aromatic, raw, mol_charge=charge
    )
    bonds, lp, fc = module.apply_eta_covalent_pi_corrections(
        atoms, bonds, lp, fc, mol_charge=charge, metal_adjacency_edges=raw
    )
    symbols = [a[1] for a in atoms]
    metal = {idx for idx, sym, *_ in atoms if module.is_TM(sym)}
    adj = [(i - 1, j - 1, a, b) for i, j, a, b in raw if (i in metal) != (j in metal)]
    dative = module.infer_dative_ml_pairs_cbc(
        symbols,
        [list(a[2:]) for a in atoms],
        bonds,
        lp,
        [fc.get(a[0], 0) for a in atoms],
        metal_adjacency_edges=adj,
    )
    mol = module.ilp_to_rdkit_mol(atoms, bonds, fc, dative_ml_pairs=dative, edges=raw)
    # A metal's upstream label is ox(M), even when covalent X bonds remain.
    # Translate it once to formal charge. The common evaluator performs its
    # usual metal-edge projection later. No target information is consulted.
    sigma = sum(order for i, j, order in bonds if (i in metal) != (j in metal))
    return mol, next(iter(metal), None), sigma


@dataclass(frozen=True)
class TMCLewisGenMethod(BenchmarkMethod):
    method_id: str = "tmc_lewisgen"

    def run(self, case):
        module = engine()
        try:
            with tempfile.NamedTemporaryFile(mode="w", suffix=".xyz", encoding="utf-8") as stream:
                stream.write(case["xyz_block"])
                stream.flush()
                atoms = module.read_xyz(stream.name)
            mol, idx, sigma = reconstruct(module, atoms, int(case["total_charge"]))
        except Exception as exc:
            return MethodRunOutput(status="error", error=str(exc))
        raw_charge = Chem.GetFormalCharge(mol)
        error = None
        smiles = None
        try:
            smiles = Chem.MolToSmiles(mol, canonical=False)
        except Exception as exc:
            error = str(exc)
        if sigma:
            atom = mol.GetAtomWithIdx(idx - 1)
            atom.SetFormalCharge(atom.GetFormalCharge() - sigma)
            mol.UpdatePropertyCache(strict=False)
        return MethodRunOutput(
            status="error" if error else "ok",
            error=error,
            predicted_smiles=smiles,
            rdkit_mol=mol,
            diagnostics={"raw_charge": raw_charge, "metal_bond_order_sum": sigma},
        )
