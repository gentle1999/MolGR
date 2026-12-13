"""Check the preflight policy without installing the benchmark packages."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from benchmarks import check_environment as check
from benchmarks.smiles_xyz_benchmark import methods


@pytest.fixture
def environment(monkeypatch):
    versions = dict(check.VERSIONS, molgr="0.1.12")
    modules = {
        name.replace("-", "_"): SimpleNamespace(
            __version__=version, __file__=f"/env/{name}/__init__.py"
        )
        for name, version in versions.items()
    }
    modules["rdkit"].__version__ = "2026.03.1"
    monkeypatch.setattr(check.platform, "python_version", lambda: "3.10.18")
    monkeypatch.setattr(check.platform, "system", lambda: "Linux")
    monkeypatch.setattr(check, "import_module", modules.__getitem__)
    distribution = SimpleNamespace(locate_file=lambda path: Path("/env") / path)
    metadata = SimpleNamespace(version=versions.__getitem__, distribution=lambda _: distribution)
    monkeypatch.setattr(check, "metadata", metadata)
    monkeypatch.setattr(check, "_entry", lambda module, name: None)
    monkeypatch.setattr(check, "_method", lambda method: {"path": Path("/env") / method})
    return versions, modules


def test_preflight_outputs_ten_methods_as_json(environment, capsys):
    assert check.main() == 0
    report = json.loads(capsys.readouterr().out)
    assert report["errors"] == {}
    assert len(report["methods"]) == 10
    assert set(report["methods"]) == {*methods.METHOD_IDS, "tmc_lewisgen"}
    assert report["packages"]["molgr"]["version"] == "0.1.12"


@pytest.mark.parametrize("problem", ["distribution", "runtime", "shadowed"])
def test_preflight_requires_installed_molgr_release(environment, problem):
    versions, modules = environment
    if problem == "distribution":
        versions["molgr"] = "0.1.12.dev6+g12c16af04"
    elif problem == "runtime":
        modules["molgr"].__version__ = "0.1.13"
    else:
        modules["molgr"].__file__ = "/checkout/src/molgr/__init__.py"
    assert "molgr" in check.check_environment()["errors"]


def test_preflight_collects_conflicts_and_preserves_json(environment, monkeypatch, capsys):
    versions, _ = environment
    versions["numpy"] = "1.26.4"

    def load(method):
        if method == "arc_perceive":
            print("output from a third-party import")
            raise ImportError("missing resonance extension")
        return {}

    monkeypatch.setattr(check, "_method", load)
    assert check.main() == 1
    captured = capsys.readouterr()
    report = json.loads(captured.out)
    assert "third-party import" in captured.err
    assert "1.26.4" in report["errors"]["numpy"]
    assert "missing resonance" in report["errors"]["arc_perceive"]
    assert "tmc_lewisgen" in report["methods"]


@pytest.mark.parametrize("method_id", ["cell2mol_v2", "tmc_lewisgen"])
def test_preflight_propagates_adapter_source_mismatch(monkeypatch, method_id):
    def mismatch():
        raise ImportError("upstream source mismatch")

    adapter = check.import_module(f"{methods.__name__}.{method_id}")
    monkeypatch.setattr(adapter, "provenance", mismatch)
    with pytest.raises(ImportError, match="upstream source mismatch"):
        check._method(method_id)


def test_arc_checks_resonance_and_revision_without_git(monkeypatch):
    imports = []

    def entry(module, name):
        imports.append((module, name))
        return Path("/arc-export") / (module.replace(".", "/") + ".py")

    monkeypatch.setattr(check, "_entry", entry)
    monkeypatch.setattr(check, "_sha256", lambda path: "digest")
    monkeypatch.setenv("ARC_REVISION", check.ARC_REVISION)
    assert check._arc()["revision"] == check.ARC_REVISION
    assert ("arc.species.perceive", "perceive_molecule_from_xyz") in imports
    assert ("arc.molecule.resonance", "generate_resonance_structures_safely") in imports
    monkeypatch.setenv("ARC_REVISION", "incorrect")
    with pytest.raises(RuntimeError, match="ARC_REVISION"):
        check._arc()


def test_yarp_refuses_an_unrecognized_tree(monkeypatch):
    fake = SimpleNamespace(__file__="/missing-yarp-package/__init__.py")
    monkeypatch.setattr(check, "import_module", lambda name: fake)
    with pytest.raises(RuntimeError, match="Unknown YARP"):
        check._yarp()
