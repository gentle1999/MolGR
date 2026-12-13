"""Read the published TMC-SpinPairs references without refitting ligand graphs."""

from __future__ import annotations

import csv
import hashlib
import json
import zlib
from itertools import groupby
from pathlib import Path

from rdkit import Chem


REPOSITORY = "https://github.com/gentle1999/TMC-SpinPairs"
REVISION = "d7232d78eff9a0d3659415d13ca49ed72bfd2f44"
VERSION = "2026-12-12"
MANIFEST_SHA256 = "ae69d63b3749393b77c7ed895902f69cdfbb0fbb043ff3d5a87ab2d443240b13"
# The first key also identifies the historical seven-dataset case store.
SECTIONS = {"spin-wbo": ("octa-mk", "duan"), "co-dioxolene": ("co-dioxolene",)}
NAMES = {"octa-mk": "Octa-MK", "duan": "Duan", "co-dioxolene": "Co-Dioxolene"}


def _checked(path, digest):
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}. Use a full checkout of {REPOSITORY} at {REVISION}."
        )
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"TMC-SpinPairs {VERSION} checksum mismatch: {path}")
    return data


def load(source: Path, dataset: str):
    """Verify the selected release files before creating an output database."""
    manifest = json.loads(_checked(source / "manifest.json", MANIFEST_SHA256))
    digests = manifest["sha256"]
    index = _checked(source / "index.csv", digests["index.csv"])
    rows = [
        row
        for row in csv.DictReader(index.decode().splitlines())
        if row["dataset"] in SECTIONS[dataset] and row["scope"] == "primary"
    ]
    files = {row["sdf"] for row in rows if row["sdf"]}
    for row in rows:
        files.add(row["metadata"])
        files.add(Path(row["metadata"]).with_suffix(".xyz").as_posix())
    for name in sorted(files):
        _checked(source / name, digests[name])
    release = {
        "repository": REPOSITORY,
        "revision": REVISION,
        "version": VERSION,
        "manifest_sha256": MANIFEST_SHA256,
        "index_sha256": digests["index.csv"],
        "sections": list(SECTIONS[dataset]),
        "scope": "primary",
        "source_licenses": {row["dataset"]: row["source_license"] for row in rows},
    }
    return release, cases(source, dataset, rows)


def _reference(mol, row, meta, elements):
    """Keep ligand radicals in the graph and store the metal count separately."""
    if (
        mol is None
        or mol.GetProp("CASE_ID") != row["id"]
        or mol.GetProp("GRAPH_SHA256") != meta["graph_sha256"]
    ):
        raise ValueError(f"Reference ID or graph mismatch: {row['id']}")
    metal = mol.GetAtomWithIdx(int(mol.GetProp("METAL_XYZ_INDEX")) - 1)
    unpaired = int(mol.GetProp("FORMAL_METAL_UNPAIRED"))
    ligand = int(row["ligand_unpaired"])
    if (
        [a.GetSymbol() for a in mol.GetAtoms()] != elements
        or metal.GetSymbol() != row["metal"]
        or metal.GetDegree()
        or metal.GetNumRadicalElectrons()
        or metal.GetFormalCharge() != int(row["metal_ox"])
        or Chem.GetFormalCharge(mol) != int(row["charge"])
        or unpaired != int(row["metal_unpaired"])
        or sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()) != ligand
        or unpaired + ligand != int(row["multiplicity"]) - 1
    ):
        raise ValueError(f"Reference atom, charge or spin mismatch: {row['id']}")
    metal.SetIntProp("MOLGR_METAL_UNPAIRED_ELECTRONS", unpaired)
    mol.UpdatePropertyCache(strict=False)
    return mol.ToBinary(Chem.PropertyPickleOptions.AllProps)


def _part(source, rows):
    # One index row per XYZ, but only retained entries have SDF records.
    metadata = source / rows[0]["metadata"]
    path = next(r["sdf"] for r in rows if r["sdf"])
    with metadata.open(encoding="utf-8") as info, metadata.with_suffix(".xyz").open(
        encoding="utf-8"
    ) as xyz, (source / path).open("rb") as sdf:
        graphs = iter(Chem.ForwardSDMolSupplier(sdf, sanitize=False, removeHs=False))
        record = 0
        for number, row in enumerate(rows, 1):
            meta = json.loads(info.readline())
            size = int(xyz.readline())
            title = xyz.readline().split()
            atoms = [xyz.readline() for _ in range(size)]
            if (
                int(row["input_row"]) != number
                or meta["id"] != row["id"]
                or title
                != [
                    f"id={row['id']}",
                    f"charge={row['charge']}",
                    f"multiplicity={row['multiplicity']}",
                ]
                or meta["benchmark"] != (row["benchmark"] == "1")
            ):
                raise ValueError(f"Index or XYZ mismatch: {row['id']}")
            # Strip state labels from XYZ comments and preserve the original call bytes.
            if row["dataset"] == "co-dioxolene":
                text = f"{size}\n\n" + "".join(atoms)
            else:
                text = f"{size}\nCartesian coordinates in angstrom\n" + "".join(
                    " ".join(line.split()) + "\n" for line in atoms
                )
                if hashlib.sha256(text.encode()).hexdigest() != meta["calculation_xyz_sha256"]:
                    raise ValueError(f"Input coordinates changed: {row['id']}")
            native = None
            if meta["benchmark"]:
                record += 1
                if row["sdf"] != path or int(row["sdf_record"]) != record:
                    raise ValueError(f"Wrong SDF record: {row['id']}")
                native = _reference(next(graphs, None), row, meta, [a.split()[0] for a in atoms])
            yield row, meta, text, native
        if info.read().strip() or xyz.read().strip() or next(graphs, None) is not None:
            raise ValueError(f"Unindexed records: {metadata}")


def cases(source, dataset, rows):
    """Emit complete pairs in the archived LS, HS order, including unscored inputs."""
    index = 0
    shared = ("dataset", "metal", "charge")
    # The Co pair changes both the metal oxidation state and the ligand charge.
    if dataset == "spin-wbo":
        shared += ("metal_ox",)
    for _, part in groupby(rows, key=lambda r: r["metadata"]):
        records = _part(source, list(part))
        for pair_id, pair in groupby(records, key=lambda item: item[0]["pair_id"]):
            states = sorted(pair, key=lambda item: item[0]["spin_label"] != "ls")
            if [s[0]["spin_label"] for s in states] != ["ls", "hs"]:
                raise ValueError(f"Incomplete spin pair: {pair_id}")
            low, high = (state[0] for state in states)
            if any(low[field] != high[field] for field in shared):
                raise ValueError(f"Inconsistent spin pair: {pair_id}")
            for row, meta, text, native in states:
                name = NAMES[row["dataset"]]
                charge, multiplicity = int(row["charge"]), int(row["multiplicity"])
                inputs = {
                    "index": index,
                    "xyz": text,
                    "charge": charge,
                    "multiplicity": multiplicity,
                }
                evidence = {
                    "source": name,
                    "source_index": index,
                    "refcode": row["id"],
                    "pair_id": pair_id,
                    "spin_label": row["spin_label"],
                    "metal": row["metal"],
                    "metal_ox": int(row["metal_ox"]),
                    "state_sha256": hashlib.sha256(
                        json.dumps(inputs, sort_keys=True).encode()
                    ).hexdigest(),
                    "graph_sha256": meta.get("graph_sha256"),
                    "wbo_sha256": meta["gxtb"][-1].get("wbo_sha256") if meta.get("gxtb") else None,
                    "issues": [row["reason"]] if row["reason"] else [],
                }
                yield (
                    dataset,
                    f"{name}:{pair_id}" if dataset == "spin-wbo" else pair_id,
                    row["spin_label"],
                    zlib.compress(text.encode()),
                    None,
                    charge,
                    multiplicity,
                    "valid" if native else "unresolved",
                    row["reason"] or meta["graph_source"],
                    json.dumps(evidence),
                    native,
                    hashlib.sha256(native).hexdigest() if native else None,
                )
                index += 1
