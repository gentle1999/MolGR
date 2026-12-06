from typing import (
    Dict,
    List,
    Literal,
    Optional,
    Protocol,
    Sequence,
    Set,
    SupportsInt,
    Tuple,
    Union,
    cast,
)

from openbabel import openbabel as ob
from openbabel import pybel
from rdkit import Chem, rdBase
from rdkit.Chem import rdqueries

from molgr import _core as core
from molgr.fallback.utils.consts import NON_METAL_DICT
from molgr.fallback.utils.electrons import (
    LONE_PAIR_COUNT_PROP,
    UNPAIRED_ELECTRON_COUNT_PROP,
    UNRESOLVED_TWO_ELECTRON_CENTER_PROP,
    get_lone_pair_count,
    get_unpaired_electron_count,
    has_unresolved_two_electron_center,
    set_lone_pair_count,
    set_unpaired_electron_count,
    set_unresolved_two_electron_center,
)
from molgr.fallback.utils.ob_graph import indexed_atoms, indexed_bonds
from molgr.utils._molecule_stereo import (
    apply_rdkit_stereo,
    extract_rdkit_stereo,
    stereo_ordered_bonds,
)


class _SwigMolecule(Protocol):
    """Native molecule handle exposed by the Open Babel Python proxy."""

    this: SupportsInt


OB_RDKIT_BOND_ORDER_MAPPING = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
    4: Chem.BondType.QUADRUPLE,
    5: Chem.BondType.AROMATIC,
}

METAL_UNPAIRED_ELECTRONS_PROP = "MOLGR_METAL_UNPAIRED_ELECTRONS"


def _explicit_bond_copy(rdmol: Chem.Mol) -> Chem.Mol:
    """Discard cached aromaticity while retaining authoritative integer bonds.

    Open Babel's aromatic flags can outlive charge and bond edits. Asking
    RDKit to Kekulize those flags can change double bonds *before* raising.
    Only actual AROMATIC bond types require a Kekule assignment; perform that
    operation on a disposable copy and propagate failures instead of returning
    a partially modified graph.
    """
    explicit = Chem.Mol(rdmol)
    bonds = [explicit.GetBondWithIdx(i) for i in range(explicit.GetNumBonds())]
    if any(b.GetBondType() == Chem.BondType.AROMATIC for b in bonds):
        Chem.Kekulize(explicit, clearAromaticFlags=True)
    for i in range(explicit.GetNumAtoms()):
        explicit.GetAtomWithIdx(i).SetIsAromatic(False)
    for bond in bonds:
        bond.SetIsAromatic(False)
    explicit.ClearComputedProps()
    explicit.UpdatePropertyCache(strict=False)
    return explicit


def _sanitize_preserving_explicit_bonds(rdmol: Chem.Mol, *, kekulize: bool) -> Chem.Mol:
    """Return a sanitized copy; never reuse a failed Kekulization's mutations."""
    sanitized = _explicit_bond_copy(rdmol)
    Chem.SanitizeMol(sanitized)
    if kekulize:
        Chem.Kekulize(sanitized)
    return sanitized


def _perceive_rdkit_bond_properties(rdmol: Chem.Mol, *, kekulize: bool) -> None:
    flags = Chem.SanitizeFlags
    ops = flags.SANITIZE_SYMMRINGS | flags.SANITIZE_FINDRADICALS | flags.SANITIZE_SETCONJUGATION
    if not kekulize:
        ops |= flags.SANITIZE_SETAROMATICITY
    Chem.SanitizeMol(rdmol, sanitizeOps=ops)


def refresh_rdkit_aromaticity(rdmol: Chem.Mol, *, kekulize: bool = False) -> None:
    """Refresh ring, conjugation and aromaticity properties in place.

    Parameters
    ----------
    rdmol : Chem.Mol
        Reconstructed graph whose radical counts must be preserved. Inputs
        with aromatic bond types are first Kekulized on a temporary copy.
    kekulize : bool, default False
        True retains localized integer bond orders while refreshing ring and
        conjugation data. False also runs RDKit aromaticity perception.

    The integer-bond path saves the fields perception can change and restores
    the graph labels on failure. Callers keep using the same molecule.
    """
    bonds = [rdmol.GetBondWithIdx(i) for i in range(rdmol.GetNumBonds())]
    if any(bond.GetBondType() == Chem.BondType.AROMATIC for bond in bonds):
        perceived = _explicit_bond_copy(rdmol)
        _perceive_rdkit_bond_properties(perceived, kekulize=kekulize)
        for i in range(rdmol.GetNumAtoms()):
            rdmol.GetAtomWithIdx(i).SetIsAromatic(perceived.GetAtomWithIdx(i).GetIsAromatic())
        for i, bond in enumerate(bonds):
            normalized = perceived.GetBondWithIdx(i)
            bond.SetBondType(normalized.GetBondType())
            bond.SetIsAromatic(normalized.GetIsAromatic())
            bond.SetIsConjugated(normalized.GetIsConjugated())
        rdmol.UpdatePropertyCache(strict=False)
        return

    atoms = [rdmol.GetAtomWithIdx(i) for i in range(rdmol.GetNumAtoms())]
    atom_state = [(atom.GetNumRadicalElectrons(), atom.GetIsAromatic()) for atom in atoms]
    bond_state = [
        (bond.GetBondType(), bond.GetIsAromatic(), bond.GetIsConjugated()) for bond in bonds
    ]
    try:
        for atom in atoms:
            atom.SetIsAromatic(False)
        for bond in bonds:
            bond.SetIsAromatic(False)
        rdmol.ClearComputedProps()
        rdmol.UpdatePropertyCache(strict=False)
        _perceive_rdkit_bond_properties(rdmol, kekulize=kekulize)
    except Exception:
        for atom, (_, aromatic) in zip(atoms, atom_state):
            atom.SetIsAromatic(aromatic)
        for bond, (kind, aromatic, conjugated) in zip(bonds, bond_state):
            bond.SetBondType(kind)
            bond.SetIsAromatic(aromatic)
            bond.SetIsConjugated(conjugated)
        # Perception may have left intermediate ring/computed caches. Discard
        # those derived values after restoring the authoritative graph fields.
        rdmol.ClearComputedProps()
        raise
    finally:
        for atom, (radicals, _) in zip(atoms, atom_state):
            atom.SetNumRadicalElectrons(radicals)
        rdmol.UpdatePropertyCache(strict=False)


def _is_metal_atomic_num(atomic_num: int) -> bool:
    return atomic_num not in NON_METAL_DICT


def _set_rdkit_unpaired_electrons(
    atom: Chem.Atom, unpaired_electrons: int, *, known: bool = True
) -> None:
    """Map unpaired electrons to RDKit and annotate only explicitly known counts."""

    if _is_metal_atomic_num(int(atom.GetAtomicNum())):
        if known:
            atom.SetIntProp(METAL_UNPAIRED_ELECTRONS_PROP, int(unpaired_electrons))
        atom.SetNumRadicalElectrons(0)
        return
    atom.SetNumRadicalElectrons(int(unpaired_electrons))
    if known:
        atom.SetIntProp(UNPAIRED_ELECTRON_COUNT_PROP, int(unpaired_electrons))


def _set_rdkit_lone_pair_count(atom: Chem.Atom, lone_pair_count: int) -> None:
    """Persist a known lone-pair count, including zero, without changing spin."""

    atom.SetIntProp(LONE_PAIR_COUNT_PROP, int(lone_pair_count))


def _set_rdkit_unresolved_two_electron_center(atom: Chem.Atom, value: bool) -> None:
    """Persist deferred two-electron occupancy without selecting singlet/triplet."""

    atom.SetBoolProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP, bool(value))


def _atom_property_query(name: str) -> Chem.Mol:
    """Match a property by presence, including explicit zero and False values."""
    query = Chem.RWMol()
    query.AddAtom(rdqueries.HasPropQueryAtom(name))
    return query.GetMol()


_ELECTRON_PROPERTY_LISTS = tuple(
    (name, f"atom.{kind}.{name}", _atom_property_query(name), create_list)
    for name, kind, create_list in (
        (METAL_UNPAIRED_ELECTRONS_PROP, "iprop", Chem.CreateAtomIntPropertyList),
        (UNPAIRED_ELECTRON_COUNT_PROP, "iprop", Chem.CreateAtomIntPropertyList),
        (LONE_PAIR_COUNT_PROP, "iprop", Chem.CreateAtomIntPropertyList),
        (UNRESOLVED_TWO_ELECTRON_CENTER_PROP, "bprop", Chem.CreateAtomBoolPropertyList),
    )
)


def refresh_atom_electron_property_lists(rdmol: Chem.Mol) -> None:
    """Rebuild MolGR's SDF property lists in place from current atom annotations.

    Call after editing electron properties or atom order. Remove old lists even
    when no atom retains the property, so SDF readers cannot resurrect a consumed
    electron annotation. Atom properties, formal charges and radicals are unchanged.
    """

    for name, list_name, query, create_list in _ELECTRON_PROPERTY_LISTS:
        if rdmol.HasProp(list_name):
            rdmol.ClearProp(list_name)
        if rdmol.HasSubstructMatch(query):
            create_list(rdmol, name)


def _finalize_metal_unpaired_electrons(rdmol: Chem.Mol) -> None:
    for atom_idx in range(rdmol.GetNumAtoms()):
        atom = rdmol.GetAtomWithIdx(atom_idx)
        if _is_metal_atomic_num(int(atom.GetAtomicNum())):
            atom.SetNumRadicalElectrons(0)
    refresh_atom_electron_property_lists(rdmol)
    rdmol.UpdatePropertyCache(strict=False)


def _restore_rdkit_unpaired_electrons(
    rdmol: Chem.Mol,
    unpaired_electrons: List[int],
) -> None:
    """Restore MolGR electron assignments overwritten by RDKit sanitization."""

    for atom, count in zip(
        rdmol.GetAtoms(),  # pyright: ignore[reportCallIssue]
        unpaired_electrons,
    ):
        prop = (
            METAL_UNPAIRED_ELECTRONS_PROP
            if _is_metal_atomic_num(int(atom.GetAtomicNum()))
            else UNPAIRED_ELECTRON_COUNT_PROP
        )
        _set_rdkit_unpaired_electrons(atom, count, known=bool(atom.HasProp(prop)))


def get_atom_unpaired_electrons(atom: Chem.Atom) -> int:
    """Return MolGR's unpaired-electron count for an RDKit atom."""

    if _is_metal_atomic_num(int(atom.GetAtomicNum())) and atom.HasProp(
        METAL_UNPAIRED_ELECTRONS_PROP
    ):
        try:
            return int(atom.GetIntProp(METAL_UNPAIRED_ELECTRONS_PROP))
        except (RuntimeError, TypeError, ValueError):
            return int(atom.GetProp(METAL_UNPAIRED_ELECTRONS_PROP))
    return int(atom.GetNumRadicalElectrons())


def get_atom_lone_pair_count(atom: Chem.Atom) -> int:
    """Return MolGR's explicit lone-pair count for an RDKit atom."""

    if not atom.HasProp(LONE_PAIR_COUNT_PROP):
        return 0
    try:
        return int(atom.GetIntProp(LONE_PAIR_COUNT_PROP))
    except (RuntimeError, TypeError, ValueError):
        return int(atom.GetProp(LONE_PAIR_COUNT_PROP))


def has_atom_unresolved_two_electron_center(atom: Chem.Atom) -> bool:
    """Return whether an RDKit atom carries MolGR's unresolved-center marker."""

    if not atom.HasProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP):
        return False
    try:
        return bool(atom.GetBoolProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP))
    except (RuntimeError, TypeError, ValueError):
        return atom.GetProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP).lower() in {
            "1",
            "true",
        }


def rdkit_to_mol_data(
    rdmol: Chem.Mol,
    *,
    perceive_radicals: bool = False,
    include_stereo: bool = True,
    include_coordinates: bool = True,
) -> core.utils.MoleculeData:
    """Build explicit-H MoleculeData without modifying the RDKit source.

    Primitive atom/bond rows cross the binding once. Coordination direction,
    isotope and annotation presence retain their existing semantics. Stereo
    and coordinates are preserved by default; comparison callers can omit
    unused fields. Radical perception follows Kekulization and explicit MolGR
    assignments override perceived counts, including known zero.
    """
    for i in range(rdmol.GetNumAtoms()):
        atom = rdmol.GetAtomWithIdx(i)
        if atom.HasQuery() or atom.GetAtomicNum() == 0:
            raise ValueError("MoleculeData does not support query or dummy atoms")
    return _convert_rdkit_graph(
        rdmol,
        perceive_radicals=perceive_radicals,
        include_stereo=include_stereo,
        include_coordinates=include_coordinates,
    )


def _convert_rdkit_graph(
    rdmol: Chem.Mol,
    *,
    perceive_radicals: bool,
    include_stereo: bool,
    include_coordinates: bool,
    atom_rows: Optional[Sequence[Tuple[int, int, int, Optional[int], int, bool, int]]] = None,
    ignore_metal_stereo: bool = False,
) -> core.utils.MoleculeData:
    """Convert an atom-validated input, optionally consuming decoded atom rows.

    Only the evaluator supplies rows, from its source diagnostics scan. They
    follow the native seven-field layout; a None radical means to read RDKit's
    post-Kekulization value. AddHs preserves original atom indices and appends
    H nodes. Element, isotope, charge and MolGR metadata survive these chemical
    operations; bond orders and unannotated radicals must be read afterwards.
    """
    covalent_orders = {
        Chem.BondType.SINGLE: 1,
        Chem.BondType.DOUBLE: 2,
        Chem.BondType.TRIPLE: 3,
        Chem.BondType.QUADRUPLE: 4,
    }
    for i in range(rdmol.GetNumBonds()):
        bond = rdmol.GetBondWithIdx(i)
        if bond.HasQuery():
            raise ValueError("MoleculeData does not support query bonds")
        bond_type = bond.GetBondType()
        if bond_type not in covalent_orders and bond_type not in (
            Chem.BondType.AROMATIC,
            Chem.BondType.DATIVE,
        ):
            raise ValueError(f"Unsupported MoleculeData bond type: {bond_type}")

    keep_coordinates = include_coordinates and bool(rdmol.GetNumConformers())
    explicit = Chem.AddHs(rdmol, addCoords=keep_coordinates)
    if include_stereo:
        Chem.AssignChiralTypesFromBondDirs(explicit, replaceExistingTags=False)
        Chem.SetBondStereoFromDirections(explicit)
    else:
        # Stereo tags can affect RDKit's choice of Kekule assignment. Clear
        # them on the AddHs copy so disabling stereo preserves the previous
        # integer graph and bounded-search behavior without another Mol copy.
        Chem.RemoveStereochemistry(explicit)
    Chem.Kekulize(explicit, clearAromaticFlags=False)
    # FINDRADICALS on aromatic 1.5-order bonds can invent P/S radicals, so
    # perception must follow integer Kekule assignment.
    if perceive_radicals:
        Chem.SanitizeMol(explicit, sanitizeOps=Chem.SanitizeFlags.SANITIZE_FINDRADICALS)
    atoms = [explicit.GetAtomWithIdx(i) for i in range(explicit.GetNumAtoms())]
    bonds = [explicit.GetBondWithIdx(i) for i in range(explicit.GetNumBonds())]
    native_rows: List[Tuple[int, int, int, int, int, bool, int]] = []
    for i, atom in enumerate(atoms):
        if atom.GetNumImplicitHs() or atom.GetNumExplicitHs():
            raise ValueError("MoleculeData requires all hydrogens to be atom nodes")
        if atom_rows is not None:
            if i < len(atom_rows):
                z, isotope, charge, unpaired, pairs, unresolved, presence = atom_rows[i]
                row = (
                    z,
                    isotope,
                    charge,
                    atom.GetNumRadicalElectrons() if unpaired is None else unpaired,
                    pairs,
                    unresolved,
                    presence,
                )
            else:
                # AddHs may restore isotopic H retained by RemoveHs. Read its
                # actual isotope instead of assuming every new node is 1H.
                row = (
                    atom.GetAtomicNum(),
                    atom.GetIsotope(),
                    atom.GetFormalCharge(),
                    atom.GetNumRadicalElectrons(),
                    0,
                    False,
                    0,
                )
            native_rows.append(row)
            continue
        atomic_num = atom.GetAtomicNum()
        metal = atomic_num not in NON_METAL_DICT
        unpaired_prop = METAL_UNPAIRED_ELECTRONS_PROP if metal else UNPAIRED_ELECTRON_COUNT_PROP
        known_unpaired = bool(atom.HasProp(unpaired_prop))
        known_pair = bool(atom.HasProp(LONE_PAIR_COUNT_PROP))
        known_unresolved = bool(atom.HasProp(UNRESOLVED_TWO_ELECTRON_CENTER_PROP))
        radical = (
            int(atom.GetProp(unpaired_prop))
            if known_unpaired
            else (0 if metal else atom.GetNumRadicalElectrons())
        )
        native_rows.append(
            (
                atomic_num,
                atom.GetIsotope(),
                atom.GetFormalCharge(),
                radical,
                get_atom_lone_pair_count(atom) if known_pair else 0,
                has_atom_unresolved_two_electron_center(atom) if known_unresolved else False,
                int(known_unpaired) | (2 if known_pair else 0) | (4 if known_unresolved else 0),
            )
        )

    bond_rows = []
    for bond in bonds:
        bond_type = bond.GetBondType()
        dative = bond_type == Chem.BondType.DATIVE
        bond_rows.append(
            (
                bond.GetBeginAtomIdx() + 1,
                bond.GetEndAtomIdx() + 1,
                0 if dative else covalent_orders[bond_type],
                False if dative else bond.GetIsAromatic(),
                1 if dative else 0,
            )
        )
    coordinates = explicit.GetConformer().GetPositions() if keep_coordinates else None
    data = core.utils._molecule_data_from_rows(native_rows, bond_rows, coordinates)
    if include_stereo:
        data.stereo, data.stereo_groups = extract_rdkit_stereo(
            explicit,
            atoms=atoms,
            bonds=bonds,
            ignore_metal_coordination=ignore_metal_stereo,
        )
    return data


def mol_data_to_pybel(mol_data: core.utils.MoleculeData) -> pybel.Molecule:
    """Copy all three electron classifications from MoleculeData to Open Babel.

    ``radical_num`` remains real unpaired electrons; lone-pair and unresolved
    fields are independent. Presence bits retain known zero/false versus unknown.
    Coordination edges are omitted; retain the source for coordination checks.
    Hydrogens must already be explicit atom nodes.
    """
    obmol = ob.OBMol()
    obmol.BeginModify()
    for atom in mol_data.atoms:
        obatom: ob.OBAtom = obmol.NewAtom()
        obatom.SetAtomicNum(atom.atomic_num)
        obatom.SetIsotope(atom.isotope)
        obatom.SetImplicitHCount(0)
        obatom.SetFormalCharge(atom.formal_charge)
        presence = atom.electron_property_presence
        if presence & 1:
            set_unpaired_electron_count(obatom, atom.radical_num)
        if presence & 2:
            set_lone_pair_count(obatom, atom.lone_pair_count)
        if presence & 4:
            set_unresolved_two_electron_center(obatom, atom.unresolved_two_electron_center)
        obatom.SetVector(atom.x, atom.y, atom.z)
    for bond in mol_data.bonds:
        if bond.kind != core.utils.BondKind.Covalent:
            continue
        obmol.AddBond(bond.begin_atom_idx, bond.end_atom_idx, bond.order)
        if bond.aromatic or bond.order == 5:
            obmol.GetBond(bond.begin_atom_idx, bond.end_atom_idx).SetAromatic()
    obmol.EndModify()
    if mol_data.stereo:
        core.utils.apply_molecule_data_stereo_to_obmol(
            mol_data, int(cast(_SwigMolecule, obmol).this)
        )
    return pybel.Molecule(obmol)


_CHARGED_QUERY = Chem.RWMol()
_CHARGED_QUERY.AddAtom(rdqueries.FormalChargeEqualsQueryAtom(0, True))
_NON_SINGLE = Chem.MolFromSmarts("*!-*")
_AtomLabel = Tuple[int, int, int, int, bool]


class _RankedAtomTemplate:
    """Share a pristine bonded graph within one native candidate stream.

    The native record and unsanitized template travel together. Never expose
    the template itself to sanitization or to a caller. Each candidate gets
    its own conformer, electron labels and full set of ordered bonds.
    """

    def __init__(self) -> None:
        self._base: Optional[core.utils.MoleculeData] = None
        self._kekule_h_indices: Tuple[int, ...] = ()
        self._completed: Set[tuple] = set()
        self._pending: tuple = ()
        self._graph: Optional[Chem.Mol] = None
        self._singles: List[Tuple[int, int, int]] = []
        self._positions: Dict[Tuple[int, int], int] = {}
        self._bonds: List[Tuple[int, int, int]] = []
        self._radicals: Dict[int, int] = {}
        self._base_labels: List[_AtomLabel] = []
        self._labels: List[_AtomLabel] = []

    def final_bond_key(self, mol: Chem.Mol) -> Optional[Tuple[Tuple[int, int, int], ...]]:
        """Read final orders on the unchanged indexed covalent edges.

        Only applicable immediately after localized template finalization.
        Sanitation and Kekulization can change orders. Delegate special
        bond types (including oriented dative bonds) to the general reader.
        """
        n = mol.GetNumBonds()
        if n != len(self._singles):
            return None
        bonds = self._singles.copy()
        for a, b in mol.GetSubstructMatches(_NON_SINGLE, uniquify=True, maxMatches=n):
            if a > b:
                a, b = b, a
            kind = int(mol.GetBondBetweenAtoms(a, b).GetBondType())
            pos = self._positions.get((a, b))
            if pos is None or kind not in (2, 3, 4):
                return None
            bonds[pos] = (a, b, kind)
        return tuple(bonds)

    def final_atom_key(self, mol: Chem.Mol) -> Tuple[_AtomLabel, ...]:
        """Complete the current template labels using final formal charges.

        Only valid for the last successful conversion immediately after
        localized finalization. That path retains indexed elements and
        custom properties, and explicitly restores the RDKit radicals.
        Start with neutral labels so charges removed by sanitization
        disappear as well as newly introduced charges being recorded.
        """
        labels = self._labels.copy()
        for (i,) in mol.GetSubstructMatches(
            _CHARGED_QUERY, uniquify=False, maxMatches=mol.GetNumAtoms()
        ):
            atom = mol.GetAtomWithIdx(i)
            z, _, count, pairs, unresolved = labels[i]
            labels[i] = (z, atom.GetFormalCharge(), count, pairs, unresolved)
        return tuple(labels)

    def mark_finalized(self) -> None:
        """Record the last template input after its final key has been computed."""
        self._completed.add(self._pending)

    def convert(
        self, record: core.utils.MoleculeData
    ) -> Union[Tuple[Chem.Mol, Dict[int, int]], Literal[False], None]:
        """Prepare a private graph, returning None for general conversion.

        False means the identical template input has already been finalized
        within this stream. Unsuccessful attempts are never marked complete.
        """
        rows = core.utils._ranked_atom_edits(record, self._base)
        if rows is None:
            return None
        reuse, geometry, edits, bonds = rows
        bond_edits = []
        if reuse:
            # Preserve the native bond indices and endpoint orientation.
            reuse = len(bonds) == len(self._bonds)
            if reuse:
                for j, (row, base) in enumerate(zip(bonds, self._bonds)):
                    if row != base:
                        if row[0] != base[0] or row[1] != base[1]:
                            reuse = False
                            break
                        bond_edits.append((j, row[2]))
            if not reuse:
                rows = core.utils._ranked_atom_edits(record, None)
                assert rows is not None
                _, geometry, edits, bonds = rows
        if reuse:
            # Geometry, property presence and ordered endpoints match the
            # pristine graph. These edits specify every remaining input field.
            assert self._graph is not None  # Stored together with the native base record.
            self._pending = (tuple(edits), tuple(bond_edits))
            if self._pending in self._completed:
                return False
            mol = Chem.Mol(self._graph)
            radicals = self._radicals.copy()
            labels = self._base_labels.copy()
        else:
            mol = Chem.RWMol()
            conf = Chem.Conformer(len(geometry))
            radicals = {}
            labels = [(0, 0, 0, 0, False)] * len(geometry)
            for i, (element, isotope, x, y, z) in enumerate(geometry):
                atom = Chem.Atom(element)
                atom.SetNoImplicit(True)
                atom.SetIsotope(isotope)
                mol.AddAtom(atom)
                conf.SetAtomPosition(i, (x, y, z))
            mol.AddConformer(conf)
        for i, charge, count, pairs, unresolved, presence in edits:
            atom = mol.GetAtomWithIdx(i)
            atom.SetFormalCharge(charge)
            _set_rdkit_unpaired_electrons(atom, count, known=bool(presence & 1))
            rd_count = atom.GetNumRadicalElectrons()
            if rd_count:
                radicals[i] = rd_count
            else:
                radicals.pop(i, None)
            if presence & 2:
                _set_rdkit_lone_pair_count(atom, pairs)
            if presence & 4:
                _set_rdkit_unresolved_two_electron_center(atom, unresolved)
            if not reuse:
                # The element and the property layout are fixed across template edits.
                atom.SetProp("smilesSymbol", atom.GetSymbol())
            atomic_num = atom.GetAtomicNum()
            unpaired = count if presence & 1 and _is_metal_atomic_num(atomic_num) else rd_count
            labels[i] = (
                atomic_num,
                0,
                unpaired,
                pairs if presence & 2 else 0,
                bool(presence & 4 and unresolved),
            )
        if reuse:
            for idx, order in bond_edits:
                mol.GetBondWithIdx(idx).SetBondType(OB_RDKIT_BOND_ORDER_MAPPING[order])
            result = mol
        else:
            assert isinstance(mol, Chem.RWMol)
            for a, b, order in bonds:
                mol.AddBond(a, b, OB_RDKIT_BOND_ORDER_MAPPING[order])
            result = mol.GetMol()
            self._singles = sorted((min(a, b), max(a, b), 1) for a, b, _ in bonds)
            self._positions = {(a, b): i for i, (a, b, _) in enumerate(self._singles)}
            self._pending = ((), ())
            self._completed.clear()
            self._bonds = bonds
            self._kekule_h_indices = tuple(i for i, row in enumerate(geometry) if row[0] in (7, 15))
            self._base_labels = labels
            self._base, self._graph, self._radicals = record, mol, radicals.copy()
        # Always sanitize a private copy with the candidate's own bond orders.
        Chem.SanitizeMol(result)
        Chem.Kekulize(result, clearAromaticFlags=True)
        if _PRESERVES_ASSIGNED_RADICALS:
            _restore_radical_counts(result, radicals)
        # The template disables implicit H everywhere. Kekulize can re-enable
        # it on aromatic N/P when removing an explicit H count (RDKit #141).
        for i in self._kekule_h_indices:
            result.GetAtomWithIdx(i).SetNoImplicit(True)
        refresh_atom_electron_property_lists(result)
        self._labels = labels
        return result, radicals


def _refresh_localized_candidate(mol: Chem.Mol, radicals: Dict[int, int]) -> None:
    """Refresh an owned, already localized graph, retaining its radical counts.

    This path is only used immediately after template conversion. A failed
    candidate is discarded, so no intermediate labels need to be rolled back.
    """
    # Full sanitization initialized the symmetrized ring set. Kekulization
    # changed bond orders but retained the ring edges and their indices.
    # Discard computed properties such as numArom, keeping just ring info.
    mol.ClearComputedProps(includeRings=False)
    mol.UpdatePropertyCache(strict=False)
    # With implicit H disabled, RDKit infers the counts for conjugation
    # from localized valences. Restore the template counts only afterward.
    Chem.AssignRadicals(mol)
    Chem.SetConjugation(mol)
    _restore_radical_counts(mol, radicals)
    mol.UpdatePropertyCache(strict=False)


# RDKit 2023.09 AssignRadicals skips atoms with an existing nonzero count.
# From 2024.03 it recomputes counts on real atoms with implicit H disabled.
_PRESERVES_ASSIGNED_RADICALS = rdBase.rdkitVersion.startswith("2023.")
_RADICAL_QUERY = Chem.RWMol()
_RADICAL_QUERY.AddAtom(rdqueries.NumRadicalElectronsEqualsQueryAtom(0, True))


def _restore_radical_counts(mol: Chem.Mol, radicals: Dict[int, int]) -> None:
    """Reconcile nonzero RDKit and template counts. An absent index means zero."""
    missing = radicals.copy()
    for (i,) in mol.GetSubstructMatches(
        _RADICAL_QUERY, uniquify=False, maxMatches=mol.GetNumAtoms()
    ):
        atom = mol.GetAtomWithIdx(i)
        wanted = missing.pop(i, 0)
        if atom.GetNumRadicalElectrons() != wanted:
            atom.SetNumRadicalElectrons(wanted)
    for i, count in missing.items():
        mol.GetAtomWithIdx(i).SetNumRadicalElectrons(count)


def mol_data_to_rdkit(
    mol_data: core.utils.MoleculeData,
    sanitize: bool = True,
    kekulize: bool = True,
) -> Chem.Mol:
    """Build an RDKit molecule from the native backend's atom and bond records.

    Parameters
    ----------
    mol_data : MoleculeData
        Native atoms in input order with coordinates, isotopes, formal charges
        and electron assignments. Bond endpoints in these records are one-based.
        Known lone-pair counts and unresolved-center flags are transferred using
        their presence bits, including known zero and False values.
    sanitize : bool, default True
        Run RDKit sanitization while preserving the stored electron assignments.
    kekulize : bool, default True
        Keep localized bond orders during sanitization. With sanitization
        disabled, True still requests best-effort Kekulization.

    Returns
    -------
    Chem.Mol
        New graph with a conformer and any supplied stereo records. Nonmetal
        unpaired electrons are represented as RDKit radicals. Metal unpaired
        counts are carried by the ``MOLGR_METAL_UNPAIRED_ELECTRONS`` property.

    Raises
    ------
    ValueError
        A coordination bond has no direction for conversion to an RDKit dative bond.
    """
    atoms = mol_data.atoms
    conf = Chem.Conformer(len(atoms))
    radicals = []
    rwmol = Chem.RWMol()
    for atom in atoms:
        atom_id = rwmol.AddAtom(Chem.Atom(atom.atomic_num))
        rd_atom = rwmol.GetAtomWithIdx(atom_id)
        conf.SetAtomPosition(atom_id, (atom.x, atom.y, atom.z))
        rd_atom.SetNoImplicit(True)
        rd_atom.SetIsotope(atom.isotope)
        rd_atom.SetFormalCharge(atom.formal_charge)
        presence = atom.electron_property_presence
        _set_rdkit_unpaired_electrons(rd_atom, atom.radical_num, known=bool(presence & 1))
        radicals.append(rd_atom.GetNumRadicalElectrons())
        if presence & 2:
            _set_rdkit_lone_pair_count(rd_atom, atom.lone_pair_count)
        if presence & 4:
            _set_rdkit_unresolved_two_electron_center(
                rd_atom,
                atom.unresolved_two_electron_center,
            )
    for bond_data in stereo_ordered_bonds(mol_data):
        if bond_data.kind == core.utils.BondKind.Dative:
            bond_type = Chem.BondType.DATIVE
        elif bond_data.kind == core.utils.BondKind.Covalent:
            bond_type = OB_RDKIT_BOND_ORDER_MAPPING.get(bond_data.order, Chem.BondType.ZERO)
        else:
            raise ValueError("RDKit conversion requires a direction for coordination bonds")
        rwmol.AddBond(
            bond_data.begin_atom_idx - 1,
            bond_data.end_atom_idx - 1,
            bond_type,
        )
        if bond_data.kind == core.utils.BondKind.Covalent and bond_data.aromatic:
            rd_bond = rwmol.GetBondBetweenAtoms(
                bond_data.begin_atom_idx - 1, bond_data.end_atom_idx - 1
            )
            rd_bond.SetIsAromatic(True)
            rd_bond.GetBeginAtom().SetIsAromatic(True)
            rd_bond.GetEndAtom().SetIsAromatic(True)
    if mol_data.stereo:
        apply_rdkit_stereo(rwmol, mol_data)
    rdmol = rwmol.GetMol()
    rdmol.AddConformer(conf)

    if sanitize:
        rdmol = _sanitize_preserving_explicit_bonds(rdmol, kekulize=kekulize)
    elif kekulize:
        Chem.KekulizeIfPossible(rdmol)
    # Sanitization preserves custom electron properties but can infer radicals.
    for index, count in enumerate(radicals):
        rdmol.GetAtomWithIdx(index).SetNumRadicalElectrons(count)
    refresh_atom_electron_property_lists(rdmol)
    rdmol.UpdatePropertyCache(strict=False)
    if mol_data.stereo:
        Chem.AssignStereochemistry(rdmol, cleanIt=False, force=True)
    return rdmol


def pybel_to_rdmol(
    omol: pybel.Molecule,
    sanitize: bool = True,
    kekulize: bool = True,
) -> Chem.Mol:
    """Convert a Pybel molecule to an RDKit graph in Open Babel atom order.

    Parameters
    ----------
    omol : pybel.Molecule
        Source of the XYZ geometry, bond orders, formal charges and MolGR
        electron annotations. Stored Open Babel stereo is transferred if present.
    sanitize : bool, default True
        Run RDKit sanitization and restore the source unpaired-electron counts.
    kekulize : bool, default True
        Retain localized bond orders during sanitization. With sanitization
        disabled, True still requests best-effort Kekulization.

    Returns
    -------
    Chem.Mol
        New graph with explicit atom nodes and a conformer read from the Pybel
        XYZ export. Real unpaired electrons, active lone pairs and unresolved
        centers retain their separate MolGR representations.
    """
    obmol = cast(ob.OBMol, omol.OBMol)
    bonds = [
        (bond.GetBeginAtomIdx() - 1, bond.GetEndAtomIdx() - 1, bond.GetBondOrder())
        for bond in indexed_bonds(obmol)
    ]
    formal_charges: List[int] = [atom.GetFormalCharge() for atom in indexed_atoms(obmol)]
    formal_radicals: List[int] = [
        get_unpaired_electron_count(atom) for atom in indexed_atoms(obmol)
    ]
    rwmol = Chem.RWMol(Chem.MolFromXYZBlock(omol.write("xyz")))
    for bond in bonds:
        rwmol.AddBond(
            bond[0], bond[1], OB_RDKIT_BOND_ORDER_MAPPING.get(bond[2], Chem.BondType.ZERO)
        )
    for atom_id, (charge, radical) in enumerate(zip(formal_charges, formal_radicals)):
        atom = rwmol.GetAtomWithIdx(atom_id)
        source = cast(ob.OBAtom, obmol.GetAtom(atom_id + 1))
        atom.SetIsotope(source.GetIsotope())
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(charge)
        _set_rdkit_unpaired_electrons(atom, radical)
    rdmol = rwmol.GetMol()
    rdmol.UpdatePropertyCache(strict=False)
    if sanitize:
        rdmol = _sanitize_preserving_explicit_bonds(rdmol, kekulize=kekulize)
    elif kekulize:
        Chem.KekulizeIfPossible(rdmol)
    _restore_rdkit_unpaired_electrons(rdmol, formal_radicals)
    for atom_id, source in enumerate(indexed_atoms(obmol)):
        atom = rdmol.GetAtomWithIdx(atom_id)
        if source.HasData(LONE_PAIR_COUNT_PROP):
            _set_rdkit_lone_pair_count(atom, get_lone_pair_count(source))
        if source.HasData(UNRESOLVED_TWO_ELECTRON_CENTER_PROP):
            _set_rdkit_unresolved_two_electron_center(
                atom, has_unresolved_two_electron_center(source)
            )
        if not source.HasData(UNPAIRED_ELECTRON_COUNT_PROP):
            prop = (
                METAL_UNPAIRED_ELECTRONS_PROP
                if _is_metal_atomic_num(int(atom.GetAtomicNum()))
                else UNPAIRED_ELECTRON_COUNT_PROP
            )
            atom.ClearProp(prop)
    _finalize_metal_unpaired_electrons(rdmol)
    if omol.OBMol.HasData(ob.StereoData):
        data = core.utils.extract_molecule_data(int(cast(_SwigMolecule, omol.OBMol).this))
        rwmol = Chem.RWMol(rdmol)
        apply_rdkit_stereo(rwmol, data)
        rdmol = rwmol.GetMol()
        Chem.AssignStereochemistry(rdmol, cleanIt=False, force=True)
    return rdmol


__all__ = [
    "METAL_UNPAIRED_ELECTRONS_PROP",
    "get_atom_lone_pair_count",
    "get_atom_unpaired_electrons",
    "has_atom_unresolved_two_electron_center",
    "mol_data_to_pybel",
    "mol_data_to_rdkit",
    "pybel_to_rdmol",
    "rdkit_to_mol_data",
    "refresh_atom_electron_property_lists",
]
