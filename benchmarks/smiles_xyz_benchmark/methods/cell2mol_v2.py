from __future__ import annotations

import hashlib
import os
import tempfile
import time
from dataclasses import dataclass
from functools import lru_cache
from importlib import import_module, metadata
from pathlib import Path
from typing import Any

from rdkit import Chem

from benchmarks.smiles_xyz_benchmark.methods.base import BenchmarkMethod, MethodRunOutput


# The release candidate advertises 2.0.0 in its wheel metadata. The prior
# development branch advertised 2.0, which compares equal under PEP 440.
TAG = "2.0.0-rc1"
REVISION = "9453962714d218f27386098be9f6ad30344896b7"
SOURCE_SHA256 = "04d8548570183ff32496845d5e57bc2b204305036d8ff8eb9a74165c8c25be5d"


def _source_hash(root: Path) -> str:
    """Hash relative names and contents of the upstream code and data files."""
    digest = hashlib.sha256()
    for path in sorted(root.rglob("*")):
        if path.suffix in (".py", ".yaml", ".pkl"):
            digest.update(path.relative_to(root).as_posix().encode() + b"\0")
            digest.update(hashlib.sha256(path.read_bytes()).digest())
    return digest.hexdigest()


@lru_cache(maxsize=1)
def _entry_point():
    root = Path(import_module("cell2mol").__file__).resolve().parent
    if _source_hash(root) != SOURCE_SHA256:
        raise RuntimeError(f"cell2mol source differs from {TAG} ({REVISION})")
    return import_module("cell2mol.xyz_molecule").get_molecule


def provenance() -> dict[str, str]:
    _entry_point()
    return {
        "tag": TAG,
        "revision": REVISION,
        "source_sha256": SOURCE_SHA256,
        "distribution_version": metadata.version("cell2mol"),
        "entry_point": "cell2mol.xyz_molecule.get_molecule",
    }


def _extract_rdmol(molecule: Any) -> Chem.Mol:
    """Copy the RC1 whole-molecule graph, retaining hydrogens and coordination."""
    if molecule is None:
        raise ValueError("cell2mol returned no molecule")
    for flag in (
        "error_get_poscharges",
        "error_multiple_distrib",
        "error_empty_distrib",
        "error_create_bonds",
    ):
        if getattr(molecule, flag, False):
            raise ValueError(f"cell2mol reported {flag}")
    direct = getattr(molecule, "rdkit_obj", None)
    if direct is None:
        raise ValueError("cell2mol returned no RDKit graph")
    # Organic outputs can retain an exact-element QueryAtom from v2's
    # charge correction. It describes a concrete atom, but MolGR's graph
    # evaluator correctly rejects query molecules. Copy its ordinary atom
    # fields without changing chemistry, atom order, bonds or coordinates.
    concrete = Chem.RWMol(direct)
    for atom in direct.GetAtoms():
        if atom.HasQuery():
            expected = f"AtomAtomicNum {atom.GetAtomicNum()} = val"
            if atom.GetAtomicNum() <= 0 or atom.DescribeQuery().strip() != expected:
                raise ValueError("cell2mol returned an unresolved atom query")
            concrete.ReplaceAtom(atom.GetIdx(), Chem.Atom(atom), preserveProps=True)
    if any(bond.HasQuery() for bond in direct.GetBonds()):
        raise ValueError("cell2mol returned an unresolved bond query")
    mol = concrete.GetMol()
    mol.UpdatePropertyCache(strict=False)
    return mol


@dataclass(frozen=True)
class Cell2MolV2Method(BenchmarkMethod):
    method_id: str = "cell2mol_v2"

    def run(self, case: dict[str, Any]) -> MethodRunOutput:
        timing_ms_breakdown: dict[str, float] = {
            "write_xyz_temp_ms": 0.0,
            "cell2mol_run_ms": 0.0,
            "extract_rdkit_ms": 0.0,
            "postprocess_ms": 0.0,
        }

        xyz_block = case.get("xyz_block")
        if not isinstance(xyz_block, str) or not xyz_block.strip():
            return MethodRunOutput(
                status="error",
                error="missing or empty xyz_block",
                timing_ms_breakdown=timing_ms_breakdown,
            )

        total_charge_value = case.get("total_charge", 0)
        try:
            total_charge = int(total_charge_value)
        except (TypeError, ValueError):
            return MethodRunOutput(
                status="error",
                error=f"invalid total_charge: {total_charge_value!r}",
                timing_ms_breakdown=timing_ms_breakdown,
            )

        try:
            get_molecule = _entry_point()
        except (ImportError, RuntimeError) as exc:
            return MethodRunOutput(
                status="skipped",
                error=f"cell2mol {TAG} unavailable: {exc}",
                timing_ms_breakdown=timing_ms_breakdown,
            )

        try:
            write_started = time.perf_counter()
            with tempfile.TemporaryDirectory() as temp_dir:
                temp_dir = os.path.abspath(temp_dir)
                temp_path = Path(temp_dir) / "input.xyz"
                temp_path.write_text(xyz_block, encoding="utf-8")
                timing_ms_breakdown["write_xyz_temp_ms"] = (
                    time.perf_counter() - write_started
                ) * 1000.0

                cell2mol_started = time.perf_counter()
                # RC1 writes multi-fragment XYZ files to the process working
                # directory even when current_dir is supplied. Each benchmark
                # worker runs one call at a time in its own process.
                previous = Path.cwd()
                try:
                    os.chdir(temp_dir)
                    mol = get_molecule(str(temp_path), "mol", total_charge, temp_dir, 0)
                finally:
                    os.chdir(previous)
                timing_ms_breakdown["cell2mol_run_ms"] = (
                    time.perf_counter() - cell2mol_started
                ) * 1000.0

                extract_started = time.perf_counter()
                rdkit_mol = _extract_rdmol(mol)
                timing_ms_breakdown["extract_rdkit_ms"] = (
                    time.perf_counter() - extract_started
                ) * 1000.0

                postprocess_started = time.perf_counter()
                warnings: list[str] = []
                predicted_smiles: str | None = None
                try:
                    # RC1 exports its own metal bonds and can omit the conformer.
                    # Serialize for inspection only. Score the original graph.
                    predicted_smiles = Chem.MolToSmiles(rdkit_mol)
                except Exception as exc:  # noqa: BLE001
                    warnings.append(f"MolToSmiles failed: {exc}")
                timing_ms_breakdown["postprocess_ms"] = (
                    time.perf_counter() - postprocess_started
                ) * 1000.0

                return MethodRunOutput(
                    status="ok",
                    error="; ".join(warnings) if warnings else None,
                    predicted_smiles=predicted_smiles,
                    rdkit_mol=rdkit_mol,
                    timing_ms_breakdown=timing_ms_breakdown,
                )
        except Exception as exc:  # noqa: BLE001
            return MethodRunOutput(
                status="error",
                error=f"cell2mol_v2 failed: {exc}",
                timing_ms_breakdown=timing_ms_breakdown,
            )
