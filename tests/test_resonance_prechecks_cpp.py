"""Regression cases for ordered positive dipole sites and charge prechecks."""

from pathlib import Path

import pytest
from openbabel import openbabel as ob

from molgr import MolGRConfig, _core
from molgr.fallback.utils.electrons import set_unpaired_electron_count


def atom(mol, element, hydrogens=0):
    site = mol.NewAtom()
    site.SetAtomicNum(element)
    site.SetImplicitHCount(hydrogens)
    return site


def assign(mol, radical):
    # Two radicals at zero charge permit a single dipole edit. The second
    # radical is isolated so only the specified donor can supply that edit.
    set_unpaired_electron_count(mol.GetAtom(radical), 1)
    set_unpaired_electron_count(atom(mol, 6), 1)
    return _core.dev.stages.eliminate.eliminate_positive_charges_ptr(int(mol.this), 0)


@pytest.mark.parametrize("radical", [1, 2])
def test_symmetric_dipole_keeps_first_orientation_before_radical_filter(radical):
    mol = ob.OBMol()
    atom(mol, 8, 1)
    atom(mol, 8, 1)
    mol.AddBond(2, 1, 1)
    expected = radical == 1
    assert assign(mol, radical) == (-int(expected), expected)
    assert mol.GetAtom(2).GetFormalCharge() == int(expected)
    assert mol.GetBond(1, 2).GetBondOrder() == 1 + int(expected)


@pytest.mark.parametrize("first", [1, 2])
def test_positive_dipole_equal_actions_follow_neighbor_insertion_order(first):
    mol = ob.OBMol()
    atom(mol, 8, 1)
    atom(mol, 8, 1)
    atom(mol, 6)
    mol.AddBond(first, 3, 1)
    mol.AddBond(3, 3 - first, 1)
    assert assign(mol, 3) == (-1, True)
    assert mol.GetAtom(first).GetFormalCharge() == 1
    assert mol.GetAtom(3 - first).GetFormalCharge() == 0


@pytest.mark.parametrize(
    ("z", "order", "h", "allowed"),
    [
        (7, 1, 2, True),
        (8, 2, 0, True),
        (15, 1, 2, True),
        (16, 2, 0, True),
        (7, 3, 0, False),
        (8, 1, 0, False),
        (6, 2, 1, False),
    ],
)
def test_positive_dipole_valence_and_bond_order(z, order, h, allowed):
    mol = ob.OBMol()
    atom(mol, 14)
    atom(mol, z, h)
    mol.AddBond(1, 2, order)
    assert assign(mol, 1) == (-int(allowed), allowed)


def test_negative_budget_prepares_ring_and_aromatic_flags():
    mol = ob.OBMol()
    for _ in range(6):
        atom(mol, 6, 1)
    for i in range(6):
        mol.AddBond(i + 1, (i + 1) % 6 + 1, 1 + i % 2)
    mol.SetAromaticPerceived(False)
    assert _core.dev.stages.eliminate.eliminate_1_3_dipole_postive_ptr(int(mol.this), -1) == (
        -1,
        False,
    )
    assert mol.HasAromaticPerceived() and mol.HasRingAtomsAndBondsPerceived()
    assert all(site.IsAromatic() for site in ob.OBMolAtomIter(mol))


def test_pair_precheck_success_without_14_edit_keeps_adjacent_oxygen_pair():
    # A missing 1,4 path must preserve the alternative with the adjacent
    # O=O bond. Gating on the edit flag instead of eligibility loses it.
    xyz = (Path(__file__).parent / "data/tmqmg/backend_parity/YEVWAX.xyz").read_text()
    cfg = MolGRConfig()
    cfg.cpp_backend.max_threads = 1
    raw = _core.pipeline.reconstruct_with_metals.xyz2omol_candidates(xyz, 0, 0, config=cfg)
    assert any(
        {bond.begin_atom_idx, bond.end_atom_idx} == {2, 3} and bond.order == 2
        for mol in raw
        for bond in mol.bonds
    )


@pytest.mark.parametrize("aromatic", ["donor", "acceptor", "bond"])
def test_dipole_aromatic_flags_apply_to_acceptor_and_bond(aromatic):
    mol = ob.OBMol()
    atom(mol, 6)
    atom(mol, 8, 1)
    atom(mol, 6)
    mol.AddBond(1, 2, 1)
    set_unpaired_electron_count(mol.GetAtom(1), 1)
    set_unpaired_electron_count(mol.GetAtom(3), 1)
    mol.GetAtom(1).SetAromatic(aromatic == "donor")
    mol.GetAtom(2).SetAromatic(aromatic == "acceptor")
    mol.GetBond(1, 2).SetAromatic(aromatic == "bond")
    mol.SetAromaticPerceived(True)
    allowed = aromatic == "donor"
    actual = _core.dev.stages.eliminate.eliminate_positive_charges_ptr(int(mol.this), 0)
    assert actual == (-int(allowed), allowed)


@pytest.mark.parametrize(("z", "h"), [(7, 2), (8, 1), (15, 2), (16, 1)])
def test_bracketed_dipole_smarts_accepts_aromatic_trivalent_phosphorus(z, h):
    # PIGLAU has an aromatic trivalent P incident to a nonaromatic single
    # bond. Open Babel treats bracketed P as an element predicate.
    mol = ob.OBMol()
    atom(mol, 14)
    atom(mol, z, h)
    atom(mol, 6)
    mol.AddBond(1, 2, 1)
    set_unpaired_electron_count(mol.GetAtom(1), 1)
    set_unpaired_electron_count(mol.GetAtom(3), 1)
    mol.GetAtom(2).SetAromatic(True)
    mol.GetBond(1, 2).SetAromatic(False)
    mol.SetAromaticPerceived(True)
    allowed = z == 15
    actual = _core.dev.stages.eliminate.eliminate_positive_charges_ptr(int(mol.this), 0)
    assert actual == (-int(allowed), allowed)
