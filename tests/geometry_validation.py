"""Compare validation on independent copies of the same Open Babel graph."""

from openbabel import openbabel as ob
from openbabel import pybel

from molgr import _core
from molgr.fallback.stages.preprocess import validate_omol


def validation_results(mol, charge, radicals):
    # Both validators may resolve electron labels. Copy before either runs.
    native = ob.OBMol(mol)
    yield "python", mol, validate_omol(pybel.Molecule(mol), charge, radicals)
    yield (
        "cpp",
        native,
        _core.dev.stages.preprocess.validate_omol_ptr(int(native.this), charge, radicals),
    )
