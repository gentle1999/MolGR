"""Multiplicity is a property of a benchmark dataset for grouping."""

from __future__ import annotations

from collections import Counter

import pytest
from rdkit import Chem

from benchmarks.dataset_xyz_benchmark.dataset_groups import classify, pool
from benchmarks.dataset_xyz_benchmark.run import metal_labels


def test_keep_mixed_datasets_whole():
    assert classify(Counter([1, 1])) == "singlets_only"
    assert classify(Counter([1, 2, 1])) == "contains_non_singlets"
    assert classify(Counter([2, 2])) == "contains_non_singlets"
    for counts in ({}, {1: 5, None: 1}, {0: 3}):
        with pytest.raises(ValueError):
            classify(counts)


def test_pool_per_structure_latency_and_eligibility():
    rows = [
        {"eligible": 2, "attempted": 2, "timed": 2, "hits_at_1": 1, "timeout_no_graph": 1},
        {"eligible": 1, "attempted": 2, "timed": 2, "hits_at_1": 1, "timeout_no_graph": 0},
    ]
    result = pool("single_graph", rows, [7, 2, 1, 10000])
    assert result["attempted"] == 4 and result["eligible"] == 3
    assert result["percent_at_1"] == 66.666667
    assert result["hits_at_10"] == "" and result["p50_ms"] == 4.5
    assert result["timeout_no_graph"] == 1
    with pytest.raises(ValueError):
        pool("single_graph", rows, [1, 2, 3])


def test_spin_annotation_is_explicit_and_unlabeled_prediction_stays_unknown():
    mol = Chem.MolFromSmiles("[Fe+2].[Cl-].[Cl-]", sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    atom = mol.GetAtomWithIdx(0)
    atom.SetNumRadicalElectrons(4)
    assert metal_labels(mol) == {"metal_charge": 2}
    atom.SetIntProp("MOLGR_METAL_UNPAIRED_ELECTRONS", 4)
    assert metal_labels(mol) == {"metal_charge": 2, "metal_radicals": 4}
    assert metal_labels(Chem.MolFromSmiles("[Fe].[Co]")) == {}
