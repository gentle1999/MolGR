"""Integration checks for the registered ARC benchmark method."""

import pytest

from benchmarks.dataset_xyz_benchmark.run import DATASET_METHOD_IDS, reconstruction_input
from benchmarks.smiles_xyz_benchmark import methods
from benchmarks.smiles_xyz_benchmark.methods import METHOD_IDS, get_method_registry


def test_optional_methods_are_registered_without_their_dependencies(monkeypatch):
    load = methods.import_module

    def without_optional(name):
        if name.rsplit(".", 1)[-1] in {"arc_perceive", "yarp"}:
            raise ModuleNotFoundError(name)
        return load(name)

    monkeypatch.setattr(methods, "import_module", without_optional)
    registry = {method.method_id: method for method in get_method_registry()}
    assert tuple(registry) == METHOD_IDS
    for name in ("arc_perceive", "yarp"):
        assert DATASET_METHOD_IDS.count(name) == 1
        assert registry[name].run({}).status == "skipped"
        with pytest.raises(ModuleNotFoundError):
            get_method_registry((name,))


@pytest.mark.parametrize(
    "xyz,charge,multiplicity",
    [
        ("4\nC 9 9 9\nC 0 0 0\nH 1.08 0 0\nH -.54 .935 0\nH -.54 -.935 0\n", 0, 2),
        (
            "5\nammonium\nN 0 0 0\nH .59 .59 .59\nH -.59 -.59 .59\n"
            "H -.59 .59 -.59\nH .59 -.59 -.59\n",
            1,
            1,
        ),
    ],
)
@pytest.mark.benchmark_integration
def test_arc_preserves_explicit_atoms_charge_and_radicals(xyz, charge, multiplicity):
    pytest.importorskip("arc")
    method = next(m for m in get_method_registry() if m.method_id == "arc_perceive")
    output = method.run(reconstruction_input(xyz, charge, multiplicity))
    assert output.status == "ok", output.error
    atoms = list(output.rdkit_mol.GetAtoms())
    assert len(atoms) == int(xyz.splitlines()[0])
    assert sum(atom.GetFormalCharge() for atom in atoms) == charge
    assert atoms[0].GetNumRadicalElectrons() == multiplicity - 1


@pytest.mark.benchmark_integration
def test_arc_clar_resonance_in_benchmark_environment():
    pytest.importorskip("arc")
    from arc.molecule import Molecule
    from arc.molecule.resonance import generate_clar_structures

    naphthalene = Molecule().from_smiles("c1ccc2ccccc2c1")
    assert len(generate_clar_structures(naphthalene)) == 2
