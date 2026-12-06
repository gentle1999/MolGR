"""The fast key must equal the indexed graph key on the finalized molecule."""

import pytest
from rdkit import Chem

from molgr import MolGRConfig, core, interface
from molgr.utils.converter import _RankedAtomTemplate


def finalize(template, record):
    mol, radicals = template.convert(record)
    return interface._finalize_rdmol(
        mol,
        "",
        backend="cpp",
        config=MolGRConfig(),
        make_stereochemistry=False,
        make_dative_bonds=False,
        localized_radicals=radicals,
    )


def test_final_nitro_charge_and_bond_type_define_key():
    template = _RankedAtomTemplate()
    atoms = [(z, 0, 0, 0, 0, False, 7) for z in (6, 7, 8, 8)]
    bonds = [(1, 2, 1, False, 0), (2, 3, 2, False, 0), (2, 4, 2, False, 0)]
    record = core.utils._molecule_data_from_rows(atoms, bonds)
    mol = finalize(template, record)
    key = interface._ranked_graph_key(mol, template)
    assert key == interface._candidate_graph_key(mol)
    assert key[0][1][1] == 1
    assert sorted(row[1] for row in key[0][2:]) == [-1, 0]
    assert sorted(row[2] for row in key[1][1:]) == [1, 2]
    # The charge-separated input already uses the final assignment. Both
    # candidates must collapse into the same key after sanitization.
    atoms = [(z, 0, charge, 0, 0, False, 7) for z, charge, *_ in key[0]]
    bonds = [(a + 1, b + 1, kind, False, 0) for a, b, kind in key[1]]
    other = core.utils._molecule_data_from_rows(atoms, bonds)
    assert interface._ranked_graph_key(finalize(template, other), template) == key


@pytest.mark.parametrize("mask", range(8))
def test_electron_labels_follow_presence_and_survive_template_reuse(mask):
    template = _RankedAtomTemplate()
    keys = []
    for count in (0, 1, 0, 2):
        atoms = [(z, 0, count - 1, count, count, bool(count), mask) for z in (6, 29)]
        mol = finalize(template, core.utils._molecule_data_from_rows(atoms, []))
        key = interface._ranked_graph_key(mol, template)
        assert key == interface._candidate_graph_key(mol)
        assert key[0][0][2] == count
        assert key[0][1][2] == (count if mask & 1 else 0)
        assert key[0][0][3] == (count if mask & 2 else 0)
        assert key[0][1][4] == bool(mask & 4 and count)
        keys.append(key)
    assert keys[0] == keys[2] and len(set(keys)) == 3


@pytest.mark.parametrize("kind", list(Chem.BondType.values.values()))
def test_bulk_bond_key_covers_every_rdkit_type_and_endpoint_direction(kind):
    mol = Chem.RWMol()
    for z in (7, 6, 29):
        mol.AddAtom(Chem.Atom(z))
    mol.AddBond(2, 0, kind)
    mol.AddBond(1, 0, Chem.BondType.DOUBLE)
    key = interface._integer_bond_key(mol)
    assert key == interface._candidate_bond_key(mol)
    assert ((2, 0, int(kind)) in key) == (kind == Chem.BondType.DATIVE)


def test_bulk_query_handles_more_than_default_match_limit():
    mol = Chem.RWMol()
    for _ in range(1005):
        mol.AddAtom(Chem.Atom(6))
    for i in reversed(range(1004)):
        mol.AddBond(i + 1, i, Chem.BondType.SINGLE)
    assert interface._integer_bond_key(mol) == tuple((i, i + 1, 1) for i in range(1004))


def test_fallback_key_keeps_dative_direction():
    mol = Chem.MolFromSmiles("N->[Cu+2]")
    assert interface._ranked_graph_key(mol, None) == interface._candidate_graph_key(mol)


def graph_record(bonds, charges=(0, 0, 0, 0)):
    return core.utils._molecule_data_from_rows(
        [(6, 0, q, 0, 0, False, 7) for q in charges],
        [(a, b, order, False, 0) for a, b, order in bonds],
    )


def test_bonded_template_rebuilds_on_endpoint_direction_order_and_count_changes():
    from molgr.utils.converter import mol_data_to_rdkit

    flags = Chem.PropertyPickleOptions.AllProps | Chem.PropertyPickleOptions.CoordsAsDouble
    template = _RankedAtomTemplate()
    first = [(1, 2, 1), (2, 3, 2)]
    for bonds in [
        first,
        [(1, 2, 2), (2, 3, 1)],
        first,
        [(2, 1, 1), (2, 3, 2)],
        first[::-1],
        [(1, 2, 2), (2, 4, 1)],
        [(4, 1, 3)],
        [],
        first,
    ]:
        r = graph_record(bonds)
        mol = finalize(template, r)
        expected = interface._finalize_rdmol(
            mol_data_to_rdkit(r),
            "",
            backend="cpp",
            make_stereochemistry=False,
            make_dative_bonds=False,
            config=MolGRConfig(),
        )
        assert type(mol) is Chem.Mol
        assert mol.ToBinary(flags) == expected.ToBinary(flags)
        assert interface._ranked_graph_key(mol, template) == interface._candidate_graph_key(mol)
        if bonds:
            mol.GetBondWithIdx(0).SetBondType(Chem.BondType.QUADRUPLE)


@pytest.mark.parametrize("kind", list(Chem.BondType.values.values()))
def test_template_key_reads_final_type_and_falls_back_for_special_types(kind):
    template = _RankedAtomTemplate()
    mol = finalize(template, graph_record([(3, 1, 1)]))
    mol.GetBondWithIdx(0).SetBondType(kind)
    assert interface._ranked_graph_key(mol, template) == interface._candidate_graph_key(mol)


def test_template_key_has_no_default_match_limit_for_charges_or_bonds():
    n = 1005
    template = _RankedAtomTemplate()
    mol = finalize(template, graph_record([(i, i + 1, 1) for i in range(1, n)], (0,) * n))
    for a in mol.GetAtoms():
        a.SetFormalCharge(-1)
    for b in mol.GetBonds():
        b.SetBondType(Chem.BondType.DOUBLE)
    assert interface._ranked_graph_key(mol, template) == interface._candidate_graph_key(mol)
