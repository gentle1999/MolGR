"""Ordered resonance moves and cleanup labels may be shared, traversal budgets may not."""

from dataclasses import asdict
from pathlib import Path

import pytest
from rdkit import Chem

from molgr import MolGRConfig, xyz_to_rdmol_candidates

FIXTURES = Path(__file__).parent / "data/tmqmg/reconstruction"


@pytest.mark.parametrize("name", ["ABATUT", "ABIRIO"])
@pytest.mark.parametrize("multiplicity", [1, 3])
@pytest.mark.parametrize("ordering", ["uff_lite_gain", "input_order"])
def test_serial_target_cache_matches_independent_buckets(name, multiplicity, ordering):
    # Both fixtures exercise empty and nonempty cleanup edits under the default
    # budget. Multiplicity 3 exercises additional targets for the same geometry.
    xyz = (FIXTURES / (name + ".xyz")).read_text()
    flags = Chem.PropertyPickleOptions.AllProps | Chem.PropertyPickleOptions.CoordsAsDouble

    def collect(threads):
        config = MolGRConfig()
        config.resonance.traversal_score = ordering
        cpp = config.cpp_backend
        cpp.enable_target_bucket_parallelism = True
        cpp.target_bucket_parallel_threshold = 1
        cpp.max_threads = cpp.target_bucket_parallel_max_threads = threads
        return [
            (mol.ToBinary(flags), asdict(details))
            for mol, details in xyz_to_rdmol_candidates(
                xyz, 0, multiplicity, backend="cpp", config=config,
                make_dative_bonds=False, make_stereochemistry=False, return_score_details=True,
            )
        ]

    independent = collect(2)
    assert independent
    assert collect(1) == independent
