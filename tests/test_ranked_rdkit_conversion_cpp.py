"""Check independent, lazy materialization of native ranked graphs."""

from pathlib import Path

import pytest
from rdkit import Chem

from molgr import MolGRConfig, core, interface
from molgr.utils.converter import _RankedAtomTemplate, mol_data_to_rdkit


FLAGS = Chem.PropertyPickleOptions.AllProps | Chem.PropertyPickleOptions.CoordsAsDouble
XYZ = (Path(__file__).parent / "data/tmqmg/reconstruction/ABAGAM.xyz").read_text()


def record(*, isotope=13, x=1.0, mask=7, charge=0, radicals=0, order=1, kind=0):
    return core.utils._molecule_data_from_rows(
        [
            (6, isotope, charge, radicals, int(bool(radicals)), bool(radicals), mask),
            (7, 0, 0, 0, 0, False, 7),
            (29, 0, 1, radicals, 0, False, mask),
        ],
        [(2, 1, order, True, kind)],
        [[x, 0, 0], [0, 0, 0], [0, 0, 3]],
    )


def finish(mol, radicals=None):
    return interface._finalize_rdmol(
        mol,
        "",
        backend="cpp",
        make_stereochemistry=False,
        make_dative_bonds=False,
        config=MolGRConfig(),
        localized_radicals=radicals,
    )


@pytest.mark.parametrize(
    "options",
    [
        {},
        {"order": 2},
        {"charge": 1, "radicals": 1},
        {"isotope": 14},
        {"x": 1.000000000000001},
        {"mask": 0, "radicals": 1},
    ],
)
def test_atom_template_matches_general_conversion(options):
    cache = _RankedAtomTemplate()
    base = record()
    for r in (base, record(**options), base):
        expected = finish(mol_data_to_rdkit(r))
        actual = finish(*cache.convert(r))
        assert actual.ToBinary(FLAGS) == expected.ToBinary(FLAGS)
        actual.GetAtomWithIdx(0).SetFormalCharge(-4)
        actual.GetConformer().SetAtomPosition(0, (8, 9, 10))


@pytest.mark.parametrize("options", [{"order": 5}, {"order": 0}, {"kind": 1}, {"kind": 2}])
def test_nonlocalized_bonds_use_general_converter(options):
    cache = _RankedAtomTemplate()
    base = record()
    cache.convert(base)
    assert cache.convert(record(**options)) is None
    assert finish(*cache.convert(base)).ToBinary(FLAGS) == finish(mol_data_to_rdkit(base)).ToBinary(
        FLAGS
    )


def test_failed_sanitization_does_not_poison_template():
    cache = _RankedAtomTemplate()
    with pytest.raises(ValueError):
        cache.convert(record(order=4))
    r = record()
    assert finish(*cache.convert(r)).ToBinary(FLAGS) == finish(mol_data_to_rdkit(r)).ToBinary(FLAGS)


def test_ranked_template_is_lazy_and_owned_by_one_generator(monkeypatch):
    ids = []
    convert = _RankedAtomTemplate.convert

    def track(self, record):
        ids.append(id(self))
        return convert(self, record)

    def stream():
        return interface.xyz_to_rdmol_candidates(
            XYZ,
            top_k=3,
            make_stereochemistry=False,
            make_dative_bonds=False,
            return_score_details=True,
        )

    monkeypatch.setattr(_RankedAtomTemplate, "convert", track)
    first, second = stream(), stream()
    assert not ids
    a, b = next(first), next(second)
    assert len(ids) == 2 and ids[0] != ids[1]
    a.mol.GetConformer().SetAtomPosition(0, (100, 200, 300))
    a.mol.GetAtomWithIdx(0).SetFormalCharge(5)
    a, b = next(first), next(second)
    assert a.details == b.details
    assert a.mol.ToBinary(FLAGS) == b.mol.ToBinary(FLAGS)
    count = len(ids)
    first.close()
    second.close()
    assert len(ids) == count


@pytest.mark.parametrize(
    "smiles",
    [
        "c1ccsc1",
        "c1cc[nH]c1",
        "c1ccc2ccccc2c1",
        "[nH+]1ccccc1",
        "[O-][N+](=O)c1ccccc1",
        "[CH2]c1ccccc1",
    ],
)
def test_localized_candidate_retains_aromatic_ring_and_electron_state(smiles):
    from molgr.utils.converter import rdkit_to_mol_data

    r = rdkit_to_mol_data(Chem.AddHs(Chem.MolFromSmiles(smiles)), include_stereo=False)
    expected = finish(mol_data_to_rdkit(r))
    actual = finish(*_RankedAtomTemplate().convert(r))
    assert actual.ToBinary(FLAGS) == expected.ToBinary(FLAGS)
    assert actual.GetRingInfo().AtomRings() == expected.GetRingInfo().AtomRings()
    assert Chem.MolToSmiles(actual) == Chem.MolToSmiles(expected)


def test_native_stereo_requires_general_conversion():
    from molgr.utils.converter import rdkit_to_mol_data

    r = rdkit_to_mol_data(Chem.MolFromSmiles("F[C@](Cl)(Br)I"))
    assert r.stereo
    assert _RankedAtomTemplate().convert(r) is None


def localized_record(smiles, *, clear_radicals=False):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    Chem.Kekulize(m, clearAromaticFlags=True)
    return core.utils._molecule_data_from_rows(
        [
            (
                a.GetAtomicNum(),
                a.GetIsotope(),
                a.GetFormalCharge(),
                0 if clear_radicals else a.GetNumRadicalElectrons(),
                0,
                False,
                7,
            )
            for a in m.GetAtoms()
        ],
        [
            (b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1, int(b.GetBondType()), False, 0)
            for b in m.GetBonds()
        ],
        [[float(i), 0.0, 0.0] for i in range(m.GetNumAtoms())],
    )


@pytest.mark.parametrize(
    "smiles", ["c1ccsc1", "c1cc[nH]c1", "c1ccc2ccccc2c1", "[CH2]C=C", "[13CH3][N+](=O)[O-]"]
)
def test_localized_refresh_preserves_perception_and_cached_valences(smiles):
    r = localized_record(smiles)
    cache = _RankedAtomTemplate()
    ref = finish(mol_data_to_rdkit(r))
    for _ in range(2):
        m = finish(*cache.convert(r))
        assert m.ToBinary(FLAGS) == ref.ToBinary(FLAGS)
        assert m.GetRingInfo().AtomRings() == ref.GetRingInfo().AtomRings()
        assert m.GetRingInfo().BondRings() == ref.GetRingInfo().BondRings()
        for a, b in zip(m.GetAtoms(), ref.GetAtoms()):
            assert not a.NeedsUpdatePropertyCache()
            assert a.GetExplicitValence() == b.GetExplicitValence()
            assert a.GetImplicitValence() == b.GetImplicitValence()
            assert a.GetNumImplicitHs() == 0
            assert a.GetNoImplicit()
            assert a.GetProp("smilesSymbol") == b.GetProp("smilesSymbol")
        assert Chem.MolToSmiles(Chem.Mol(m)) == Chem.MolToSmiles(Chem.Mol(ref))
        m.GetAtomWithIdx(0).ClearProp("smilesSymbol")


def test_template_reuses_rings_and_refreshes_localized_conjugation(monkeypatch):
    r = localized_record("c1cc[nH]c1")
    calls = []
    sanitize = Chem.SanitizeMol
    update = Chem.Mol.UpdatePropertyCache

    def perceive(m, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL):
        calls.append(sanitizeOps)
        return sanitize(m, sanitizeOps=sanitizeOps)

    def refresh(m, strict=True):
        calls.append("cache")
        return update(m, strict=strict)

    def trace(name):
        original = getattr(Chem, name)

        def traced(m):
            calls.append(name)
            return original(m)

        return traced

    monkeypatch.setattr(Chem, "SanitizeMol", perceive)
    monkeypatch.setattr(Chem.Mol, "UpdatePropertyCache", refresh)
    for name in ("AssignRadicals", "SetConjugation"):
        monkeypatch.setattr(Chem, name, trace(name))
    finish(*_RankedAtomTemplate().convert(r))
    assert calls == [
        Chem.SanitizeFlags.SANITIZE_ALL,
        "cache",
        "AssignRadicals",
        "SetConjugation",
        "cache",
    ]


def test_sparse_radicals_write_only_changes_including_missing_nonzero(monkeypatch):
    from molgr.utils.converter import _restore_radical_counts

    mol = Chem.RWMol()
    for count in [1, 0, 1, 2, 0]:
        atom = Chem.Atom(6)
        atom.SetNumRadicalElectrons(count)
        mol.AddAtom(atom)
    desired = {1: 1, 2: 1, 3: 1}
    writes = []
    setter = Chem.Atom.SetNumRadicalElectrons

    def set_count(atom, count):
        writes.append((atom.GetIdx(), count))
        setter(atom, count)

    monkeypatch.setattr(Chem.Atom, "SetNumRadicalElectrons", set_count)
    _restore_radical_counts(mol, desired)
    _restore_radical_counts(mol, desired)
    assert sorted(writes) == [(0, 0), (1, 1), (3, 1)]
    assert desired == {1: 1, 2: 1, 3: 1}
    assert [a.GetNumRadicalElectrons() for a in mol.GetAtoms()] == [0, 1, 1, 1, 0]


def test_sparse_radicals_handle_more_than_1000_matches():
    from molgr.utils.converter import _restore_radical_counts

    mol = Chem.RWMol()
    atom = Chem.Atom(6)
    atom.SetNumRadicalElectrons(1)
    for _ in range(1005):
        mol.AddAtom(atom)
    _restore_radical_counts(mol, {})
    assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())


@pytest.mark.parametrize("legacy", [False, True])
def test_restore_order_respects_radical_assignment_policy(monkeypatch, legacy):
    from molgr.utils import converter

    # Inject a difference after Kekulization and observe the counts
    # consumed by localized assignment, conjugation and the caller.
    monkeypatch.setattr(converter, "_PRESERVES_ASSIGNED_RADICALS", legacy)
    kekulize = Chem.Kekulize
    stages = []

    def inject(m, **kwargs):
        kekulize(m, **kwargs)
        m.GetAtomWithIdx(0).SetNumRadicalElectrons(2)

    def assign(m):
        a = m.GetAtomWithIdx(0)
        stages.append(a.GetNumRadicalElectrons())
        a.SetNumRadicalElectrons(3)

    def conjugate(m):
        stages.append(m.GetAtomWithIdx(0).GetNumRadicalElectrons())

    monkeypatch.setattr(Chem, "Kekulize", inject)
    monkeypatch.setattr(Chem, "AssignRadicals", assign)
    monkeypatch.setattr(Chem, "SetConjugation", conjugate)
    m = finish(*_RankedAtomTemplate().convert(record(radicals=1)))
    assert stages == [1 if legacy else 2, 3]
    assert m.GetAtomWithIdx(0).GetNumRadicalElectrons() == 1
    assert m.GetAtomWithIdx(2).GetNumRadicalElectrons() == 0


def test_template_hydrogen_policy_survives_kekulize_and_template_replacement(monkeypatch):
    records = [localized_record(x) for x in ("CN", "CN", "PC", "CP", "CC")]
    kekulize = Chem.Kekulize

    def inject(m, **kwargs):
        kekulize(m, **kwargs)
        for a in m.GetAtoms():
            if a.GetAtomicNum() in (7, 15):
                a.SetNoImplicit(False)

    monkeypatch.setattr(Chem, "Kekulize", inject)
    cache = _RankedAtomTemplate()
    for r in records:
        m = finish(*cache.convert(r))
        assert all(a.GetNoImplicit() for a in m.GetAtoms())


def test_vinylcarbene_keeps_conjugation_from_inferred_radicals():
    # The divalent terminal carbon has zero assigned unpaired electrons.
    # RDKit infers two for the localized perception step. Moving the final
    # restoration ahead of SetConjugation changes both C-C bond flags.
    r = localized_record("[CH]C=C", clear_radicals=True)
    reference = finish(mol_data_to_rdkit(r))
    actual = finish(*_RankedAtomTemplate().convert(r))
    assert actual.GetAtomWithIdx(0).GetNumRadicalElectrons() == 0
    assert actual.ToBinary(FLAGS) == reference.ToBinary(FLAGS)
    assert [b.GetIsConjugated() for b in actual.GetBonds()] == [
        b.GetIsConjugated() for b in reference.GetBonds()
    ]


def test_restore_policy_matches_loaded_rdkit():
    from rdkit import rdBase

    from molgr.utils.converter import _PRESERVES_ASSIGNED_RADICALS

    # Probe a saturated carbon with a stale nonzero count under the same
    # hydrogen policy as the localized template.
    m = Chem.AddHs(Chem.MolFromSmiles("C"))
    atom = m.GetAtomWithIdx(0)
    atom.SetNoImplicit(True)
    atom.SetNumRadicalElectrons(1)
    m.UpdatePropertyCache(strict=False)
    Chem.AssignRadicals(m)
    assert atom.GetNumRadicalElectrons() == int(_PRESERVES_ASSIGNED_RADICALS), rdBase.rdkitVersion


def test_exact_repeat_requires_a_successful_key_in_this_template():
    cache = _RankedAtomTemplate()
    r = record()
    for _ in range(2):
        assert isinstance(cache.convert(r), tuple)
    cache.mark_finalized()
    assert cache.convert(record()) is False
    for variant in (record(order=2), record(charge=1), record(radicals=1)):
        assert isinstance(cache.convert(variant), tuple)
        cache.mark_finalized()
        assert cache.convert(variant) is False
    assert cache.convert(r) is False
    assert cache.convert(record(kind=1)) is None
    assert isinstance(cache.convert(record(isotope=14)), tuple)
    cache.mark_finalized()
    assert isinstance(cache.convert(r), tuple)
    assert isinstance(_RankedAtomTemplate().convert(r), tuple)


def test_early_duplicate_filter_retries_after_finalize_failure(monkeypatch):
    rows = [record(), record(), record(order=2), record(), record(order=2)]
    native = core.pipeline.reconstruct_with_metals
    monkeypatch.setattr(native, "xyz2omol_candidates", lambda *a, **kw: rows)
    attempts = []
    finalize = interface._finalize_rdmol

    def maybe_fail(m, *args, **kwargs):
        attempts.append(int(m.GetBondWithIdx(0).GetBondType()))
        if len(attempts) == 1:
            raise ValueError("temporary failure")
        return finalize(m, *args, **kwargs)

    monkeypatch.setattr(interface, "_finalize_rdmol", maybe_fail)
    it = interface.xyz_to_rdmol_candidates(
        XYZ, top_k=None, make_dative_bonds=False, make_stereochemistry=False
    )
    first = next(it)
    first.GetBondWithIdx(0).SetBondType(Chem.BondType.TRIPLE)
    assert [int(m.GetBondWithIdx(0).GetBondType()) for m in it] == [2]
    assert attempts == [1, 1, 2]
