"""Read the pinned, independently published tmQMg-Corrected standard.

The old in-tree draft and upstream CSV labels are not benchmark standards.
See benchmarks/dataset_xyz_benchmark/README.md#tmqmg-corrected for checkout instructions; no implicit network access.
"""

from __future__ import annotations

import base64
import hashlib
import json
import zlib
from pathlib import Path


REPOSITORY = "https://github.com/gentle1999/tmQMg-Corrected"
REVISION = "55fe3f25ace25a4740fa5e06f8abd338e6d78f94"
VERSION = "2026-12-12"
MANIFEST_SHA256 = "46172ec60d96bde10dc9ede57faeb38283b3e7e46b3e8e119bf57d958ddb596c"

# Offline regression fixtures retain the exact native targets they were built from.
FIXTURE_REVISION = "aac372de0e859a6daf451084abe84a9ae58ad8e6"
FIXTURE_VERSION = "2026-11-23"
FIXTURE_MANIFEST_SHA256 = "ea04563079dfe4344601f6c896e36c24a847a69e4f320ec4f906a69203c3faf3"
DATASET = Path(__file__).resolve().parents[2] / ".local" / "datasets" / "tmqmg-corrected"


# The V3000 release defines these in scripts/dataset.py and scripts/rescore.py.
_TRANSITION_METALS = {*range(21, 31), *range(39, 49), *range(72, 81), 57, 71}
_COMPARISON = {
    "use_chirality": False,
    "ignore_metal_coordination_bonds": True,
    "max_resonance": 100000,
    "comparison_timeout_seconds": 60,
}


def load_manifest(directory: Path, *, fixtures=False) -> dict:
    version = FIXTURE_VERSION if fixtures else VERSION
    revision = FIXTURE_REVISION if fixtures else REVISION
    checksum = FIXTURE_MANIFEST_SHA256 if fixtures else MANIFEST_SHA256
    path = Path(directory) / "manifest.json"
    if not path.is_file():
        raise FileNotFoundError(
            f"tmQMg-Corrected {version} is not installed at {directory}. "
            f"Check out {REPOSITORY} at {revision}; see benchmarks/dataset_xyz_benchmark/README.md#tmqmg-corrected. "
            "Use prepare --dataset tmqmg-corrected --source to select that checkout. The old bundled dataset is retired."
        )
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(
            f"Not the pinned tmQMg-Corrected {version} manifest: {path}. "
            f"Use {REPOSITORY} at {revision}, not the old draft or upstream labels."
        )
    return json.loads(data)


def provenance(directory: Path, *, fixtures=False) -> dict:
    manifest = load_manifest(directory, fixtures=fixtures)
    return {
        "dataset": manifest["dataset"],
        "version": manifest["version"],
        "repository": REPOSITORY,
        "revision": FIXTURE_REVISION if fixtures else REVISION,
        "manifest_sha256": FIXTURE_MANIFEST_SHA256 if fixtures else MANIFEST_SHA256,
        "inputs": manifest["inputs"],
        "targets": manifest["targets"],
        "exclusions": manifest.get("exclusions", {}),
        "benchmark": manifest["benchmark"] if "benchmark" in manifest else dict(_COMPARISON),
    }


def _sdf_records(stream):
    record = []
    for line in stream:
        if line.rstrip(b"\r\n") == b"$$$$":
            yield b"".join(record)
            record = []
        else:
            record.append(line)
    if record:
        raise ValueError("Truncated corrected SDF record")


def _v3000_reference(record, props):
    """Apply the release's singlet M=C convention without sanitizing the ligand graph."""
    from rdkit import Chem

    case = props[b"CASE_ID"]
    block, end, _ = record.partition(b"M  END\n")
    if not end or hashlib.sha256(block + end).hexdigest() != props[b"GRAPH_SHA256"]:
        raise ValueError(f"Incorrect V3000 graph checksum for {case}")
    mol = Chem.MolFromMolBlock((block + end).decode("ascii"), sanitize=False, removeHs=False)
    if mol is None or Chem.GetFormalCharge(mol) != int(props[b"INPUT_CHARGE"]):
        raise ValueError(f"Unreadable V3000 graph or incorrect charge for {case}")
    metals = []
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
        if atom.GetAtomicNum() in _TRANSITION_METALS:
            metals.append(atom)
    mol.UpdatePropertyCache(strict=False)
    if len(metals) != 1 or props[b"INPUT_MULTIPLICITY"] != "1":
        raise ValueError(f"Expected a mononuclear singlet for {case}")
    metal = metals[0]
    sites = []
    for bond in metal.GetBonds():
        carbon = bond.GetOtherAtom(metal)
        if bond.GetBondType() != Chem.BondType.DOUBLE or carbon.GetAtomicNum() != 6:
            continue
        if (
            carbon.GetFormalCharge()
            or carbon.GetNumRadicalElectrons()
            or sum(b.GetBondTypeAsDouble() for b in carbon.GetBonds()) != 4
        ):
            raise ValueError(f"Invalid M=C carbon for {case}")
        sites.append(carbon.GetIdx() + 1)
        carbon.SetIntProp("MOLGR_UNPAIRED_ELECTRON_COUNT", 0)
        carbon.SetBoolProp("MOLGR_UNRESOLVED_TWO_ELECTRON_CENTER", False)
    expected = json.dumps(sorted(sites), separators=(",", ":")) if sites else None
    if props.get(b"PAIRED_CARBENES") != expected:
        raise ValueError(f"PAIRED_CARBENES disagrees with the graph for {case}")
    graph = mol.ToBinary(Chem.PropertyPickleOptions.AtomProps)
    return base64.b64encode(zlib.compress(graph, 1)).decode("ascii")


def rows(directory: Path, *, include_excluded=False):
    """Yield released inputs/targets; optionally retain excluded inputs for coverage.

    Validate the manifest and each consumed part before yielding any of its rows.
    Use the deposited XYZ text instead of coordinates rounded by an SDF reader.
    """
    directory = Path(directory)
    manifest = load_manifest(directory)
    total_inputs = total_targets = 0
    for part in manifest["parts"]:
        for key in ("sdf", "xyz"):
            path = directory / part[key]
            digest = hashlib.sha256()
            with path.open("rb") as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
            if digest.hexdigest() != manifest["sha256"][part[key]]:
                raise ValueError(f"Incorrect corrected dataset file: {path}")
        with (directory / part["sdf"]).open("rb") as sdf, (directory / part["xyz"]).open(
            "rb"
        ) as xyz:
            records = _sdf_records(sdf)
            target = next(records, None)
            targets = inputs = 0
            for count in xyz:
                inputs += 1
                comment = dict(item.split("=", 1) for item in xyz.readline().decode().split())
                case_id = comment["id"]
                atom_lines = [xyz.readline() for _ in range(int(count))]
                if not atom_lines or any(not line.strip() for line in atom_lines):
                    raise ValueError(f"Truncated corrected XYZ record: {case_id}")
                atoms = b"".join(atom_lines)
                original_xyz = count + b"\n" + atoms
                if target is None or target.partition(b"\n")[0] != case_id.encode():
                    if include_excluded:
                        yield {
                            "id": case_id,
                            "charge": comment["charge"],
                            "multiplicity": comment["multiplicity"],
                            "xyz": original_xyz.decode(),
                            "native_graph": None,
                        }
                    continue
                props = {}
                for field in target.split(b"\n>  <")[1:]:
                    key, value = field.split(b">\n", 1)
                    if key in {
                        b"CASE_ID",
                        b"INPUT_CHARGE",
                        b"INPUT_MULTIPLICITY",
                        b"XYZ_SHA256",
                        b"NATIVE_GRAPH_ZLIB_BASE64",
                        b"GRAPH_SHA256",
                        b"PAIRED_CARBENES",
                        b"INFERRED_ASSIGNMENT",
                        b"GRAPH_SOURCE",
                    }:
                        props[key] = value.partition(b"\n")[0].decode("ascii")
                if (
                    props[b"CASE_ID"] != case_id
                    or props[b"INPUT_CHARGE"] != comment["charge"]
                    or props[b"INPUT_MULTIPLICITY"] != comment["multiplicity"]
                    or hashlib.sha256(original_xyz).hexdigest() != props[b"XYZ_SHA256"]
                ):
                    raise ValueError(f"Incorrect XYZ for selected graph {case_id}")
                if manifest["layout_version"] == 9:
                    native = _v3000_reference(target, props)
                else:
                    native = props[b"NATIVE_GRAPH_ZLIB_BASE64"]
                    graph = zlib.decompress(base64.b64decode(native))
                    if hashlib.sha256(graph).hexdigest() != props[b"GRAPH_SHA256"]:
                        raise ValueError(f"Incorrect native graph for {case_id}")
                yield {
                    "id": case_id,
                    "charge": comment["charge"],
                    "multiplicity": comment["multiplicity"],
                    "xyz": original_xyz.decode(),
                    "native_graph": native,
                    "graph_sha256": props[b"GRAPH_SHA256"],
                    "paired": b"PAIRED_CARBENES" in props,
                    "inferred": b"INFERRED_ASSIGNMENT" in props,
                    "graph_source": props.get(b"GRAPH_SOURCE"),
                }
                targets += 1
                target = next(records, None)
            if target is not None or inputs != part["inputs"] or targets != part["targets"]:
                raise ValueError(f"Incomplete corrected dataset part {part['sdf']}")
            total_inputs += inputs
            total_targets += targets
    if total_inputs != manifest["inputs"] or total_targets != manifest["targets"]:
        raise ValueError("Incomplete tmQMg-Corrected dataset")
