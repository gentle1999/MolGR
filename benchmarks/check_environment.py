"""Check all ten XYZ benchmark implementations in one process, without running a case."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import sys
from contextlib import redirect_stdout
from importlib import import_module, metadata
from pathlib import Path


PYTHON = "3.10.18"
VERSIONS = {
    "numpy": "2.2.6",
    "scipy": "1.15.3",
    "rdkit": "2026.3.1",
    "openbabel": "3.2.1",
    "molgr": "0.1.12",
    "cell2mol": "2.0.0",
    "pulp": "3.3.0",
    "xyzgraph": "1.6.10",
    "xyz2mol-tm": "0.1",
}
ARC_REVISION = "08742a03375eabd0f5f9e4dfaea05271eb9bcdb5"
CBC_SHA256 = "2e17077752aa52b06385ad248c9e90bb4f1ce34038c34c94e1012ca6adea5cc7"
# The v3.0.1 wheel omits reaction/external and reaction/conf_sampling. All
# 38 shipped files are identical to the corresponding files in the source tree.
YARP_SOURCES = {
    "f7daa376aeabc41883fa624b3a5b172709fa42d9ef9f3442c7c339f0531da4a2": "source",
    "d2b5009a1b121ad1ba875f1dc8e1913063c7159a188ce8aafb56f9bab4eb2640": "wheel",
}


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _expect(name, actual, expected):
    if actual != expected:
        raise RuntimeError(f"{name}: expected {expected}, found {actual}")


def _entry(module, name):
    if (
        module == "rdkit.Chem.MolStandardize.rdMolStandardize"
        and module not in sys.modules
        and "openbabel._openbabel" in sys.modules
    ):
        raise ImportError("Check the benchmark environment in a fresh Python process")
    loaded = import_module(module)
    if not callable(getattr(loaded, name, None)):
        raise ImportError(f"Missing callable {module}.{name}")
    return Path(loaded.__file__).resolve()


def _yarp():
    # Use the same relative-name and content digest as dataset_xyz_benchmark.run.
    root = Path(import_module("yarp").__file__).resolve().parent
    files = {str(p.relative_to(root)): _sha256(p) for p in sorted(root.rglob("*.py"))}
    digest = hashlib.sha256(json.dumps(files).encode()).hexdigest()
    if digest not in YARP_SOURCES:
        raise RuntimeError(f"Unknown YARP v3.0.1 source at {root}: {digest}")
    return {
        "path": root,
        "version": "3.0.1",
        "source": YARP_SOURCES[digest],
        "source_sha256": digest,
        "python_files": len(files),
    }


def _arc():
    perceive = _entry("arc.species.perceive", "perceive_molecule_from_xyz")
    resonance = _entry("arc.molecule.resonance", "generate_resonance_structures_safely")
    _expect("ARC package root", resonance.parents[1], perceive.parents[1])
    marker = perceive.parents[2] / "ARC_REVISION"
    revision = marker.read_text().strip() if marker.is_file() else os.getenv("ARC_REVISION")
    _expect("ARC_REVISION", revision, ARC_REVISION)
    _expect("ARC_REVISION environment", os.getenv("ARC_REVISION", revision), revision)
    return {
        "revision": revision,
        "perceive": perceive,
        "perceive_sha256": _sha256(perceive),
        "resonance": resonance,
        "resonance_sha256": _sha256(resonance),
        "ring_decomposer": _entry("py_rdl.wrapper", "DataInternal"),
        "lp_solve": _entry("lpsolve55", "lpsolve"),
    }


def _xyz2mol():
    from benchmarks.smiles_xyz_benchmark.methods import xyz2mol_tm

    loader = xyz2mol_tm._load_reconstructor()
    if not callable(loader):
        raise ImportError("xyz2mol_tm.get_tmc_mol unavailable")
    prefix = "xyz2mol_tm.huckel_to_smiles."
    local = _entry(prefix + "xyz2mol_local", "xyz2mol")
    metal = _entry(prefix + "xyz2mol_tmc", "get_tmc_mol")
    # These are the two upstream files used by the XYZ router. Check the loaded
    # files even when a source copy shadows an installed package on PYTHONPATH.
    _expect(
        "xyz2mol_local",
        _sha256(local),
        "946bea9047e1253a4c9e108ef2a256a8c5aedcedcf9b1bd9f0cec915c1358794",
    )
    _expect(
        "xyz2mol_tmc",
        _sha256(metal),
        "13f19d40b34cb860dfb6cd6390109bb92113f22d963208c237b56b7cb32ff52e",
    )
    return {"local": local, "metal": metal, "revision": "db2734b084045ef895528c7a3d5040d38da23983"}


def _method(method_id):
    from benchmarks.smiles_xyz_benchmark.methods import get_method_registry

    entries = (method_id, "xyz2mol_tm_local") if method_id == "xyz2mol_tm" else (method_id,)
    adapters = get_method_registry(entries)
    _expect("registered adapters", tuple(a.method_id for a in adapters), entries)
    adapter = import_module(type(adapters[0]).__module__)
    if method_id == "cell2mol_v2":
        return {**adapter.provenance(), "path": _entry("cell2mol.xyz_molecule", "get_molecule")}
    if method_id == "tmc_lewisgen":
        info = adapter.provenance()
        _expect("CBC SHA-256", info["cbc_sha256"], CBC_SHA256)
        engine = adapter.engine()
        return {**info, "path": engine.__file__, "cbc": engine.pulp.PULP_CBC_CMD(msg=False).path}
    if method_id == "yarp":
        return _yarp()
    if method_id == "arc_perceive":
        return _arc()
    if method_id == "xyz2mol_tm":
        return _xyz2mol()
    if method_id in ("molgr_cpp", "molgr_fallback"):
        native = method_id == "molgr_cpp"
        module = "molgr._core.pipeline" if native else "molgr.fallback.pipeline"
        engine = _entry(module + ".reconstruct_with_metals", "xyz2omol_candidates")
        return {
            "version": import_module("molgr").__version__,
            "interface": _entry("molgr.interface", "xyz_to_rdmol_candidates"),
            "path": engine,
            "sha256": _sha256(engine),
        }
    module, name = {
        "rdkit_determine_bonds": ("rdkit.Chem.rdDetermineBonds", "DetermineBonds"),
        "openbabel_read_xyz": ("openbabel.pybel", "readstring"),
        "xyzgraph_cheminf_full": ("xyzgraph.graph_builders", "build_graph"),
    }[method_id]
    return {"path": _entry(module, name)}


def check_environment():
    """Collect independent errors so a failed check still explains what loaded."""
    errors, packages, methods = {}, {}, {}
    report = {
        "python": platform.python_version(),
        "executable": sys.executable,
        "system": platform.system(),
        "packages": packages,
        "methods": methods,
        "errors": errors,
    }
    for name, expected in (("python", PYTHON), ("system", "Linux")):
        if report[name] != expected:
            errors[name] = f"expected {expected}, found {report[name]}"
    try:
        # Load RDKit's Hückel and standardization extensions before Open Babel
        # or MolGR. Reversing the order can crash the Linux RDKit wheel.
        from benchmarks.smiles_xyz_benchmark.methods import METHOD_IDS

        method_ids = (*METHOD_IDS, "tmc_lewisgen")
        _expect("number of distinct methods", len(set(method_ids)), 10)
        _entry("rdkit.Chem.rdEHTTools", "RunMol")
        _entry("rdkit.Chem.MolStandardize.rdMolStandardize", "Normalize")
    except Exception as exc:
        errors["registry"] = str(exc)
        return report
    for name, expected in VERSIONS.items():
        try:
            package = import_module(name.replace("-", "_"))
            version = metadata.version(name)
            packages[name] = {"version": version, "path": package.__file__}
            _expect(name, version, expected)
            if name == "molgr":
                _expect("molgr runtime", package.__version__, expected)
                # Checkout imports may report the installed wheel's version.
                installed = metadata.distribution(name).locate_file("molgr/__init__.py")
                _expect("molgr wheel path", Path(package.__file__).resolve(), installed.resolve())
            elif name in ("numpy", "scipy", "rdkit", "openbabel"):
                # RDKit's Python module uses a zero-padded month.
                runtime = ".".join(str(int(n)) for n in package.__version__.split("."))
                _expect(f"{name} runtime", runtime, version)
        except Exception as exc:
            errors[name] = str(exc)
    for method in method_ids:
        try:
            methods[method] = _method(method)
        except Exception as exc:
            errors[method] = f"{type(exc).__name__}: {exc}"
    return report


def main():
    with redirect_stdout(sys.stderr):
        report = check_environment()
    print(json.dumps(report, indent=2, sort_keys=True, default=str))
    return int(bool(report["errors"]))


if __name__ == "__main__":
    raise SystemExit(main())
