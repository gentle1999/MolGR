"""Reconstruct explicit-hydrogen RDKit molecules from Cartesian coordinates.

Use ``xyz_to_rdmol`` for one assignment or ``xyz_to_rdmol_candidates`` for
the ranked assignments of a single XYZ frame. For a finite
collection, ``molgr.iter_xyz_to_rdmol_batch`` yields a molecule and a diagnostic
status alongside each request.
"""

from __future__ import annotations  # noqa: I001

from collections.abc import Generator
from copy import deepcopy
from typing import Literal, overload

# Keep RDKit ahead of Open Babel: importing pybel first segfaults on cp313 manylinux.
# isort: off
from rdkit import Chem
from openbabel import pybel
# isort: on

from molgr.candidates import CandidateScoreDetails, RankedCandidate
from molgr.config import CONFIG, MolGRConfig
from molgr.diagnostics import (
    ReconstructionDiagnostics,
    ReconstructionError,
    ReconstructionFailureCode,
)
from molgr.fallback import xyz2omol
from molgr.fallback.pipeline.reconstruct_with_metals import xyz2omol_candidates
from molgr.process_guard import ensure_current_process
from molgr.utils.converter import (
    _RankedAtomTemplate,
    _refresh_localized_candidate,
    get_atom_lone_pair_count,
    get_atom_unpaired_electrons,
    has_atom_unresolved_two_electron_center,
    mol_data_to_rdkit,
    pybel_to_rdmol,
    refresh_rdkit_aromaticity,
)
from molgr.utils.post_process import _CoordinationCache, _make_dative_bond, make_dative_bond
from molgr.utils.post_process import make_stereochemistry as restore_stereochemistry
from molgr.utils.smiles import (
    SmilesRoundtripError,
    normalize_smiles_hydrogens,
    validate_smiles_roundtrip,
)

from . import _core as core


def _suspicious_rdmol_from_input_xyz(
    xyz_block: str,
    diagnostics: ReconstructionDiagnostics | None = None,
) -> Chem.Mol:
    r"""Return Open Babel's initial bond perception for inspection after a failure.

    Parameters
    ----------
    xyz_block : str
        Original XYZ frame, including hydrogens, with coordinates in angstroms.
    diagnostics : ReconstructionDiagnostics, optional
        If supplied, attach its code, stage and JSON record as molecule properties.

    Returns
    -------
    Chem.Mol
        Graph converted without sanitization or Kekulization, marked with
        ``_MolGRReconstructionStatus="suspicious_fallback"``. Its bond orders and
        electron assignments have not passed MolGR's charge and spin checks.

    Raises
    ------
    OSError
        Open Babel could not parse the original XYZ frame.

    Examples
    --------
    >>> from molgr.interface import _suspicious_rdmol_from_input_xyz
    >>> water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
    >>> mol = _suspicious_rdmol_from_input_xyz(water)
    >>> mol.GetNumAtoms(), mol.GetProp("_MolGRReconstructionStatus")
    (3, 'suspicious_fallback')
    """

    omol = pybel.readstring("xyz", xyz_block)
    omol.OBMol.ConnectTheDots()
    omol.OBMol.PerceiveBondOrders()
    rdmol = pybel_to_rdmol(omol, sanitize=False, kekulize=False)
    rdmol.SetProp("_MolGRReconstructionStatus", "suspicious_fallback")
    if diagnostics is not None:
        rdmol.SetProp("_MolGRReconstructionFailureCode", diagnostics.code.value)
        rdmol.SetProp("_MolGRReconstructionFailureStage", diagnostics.stage)
        rdmol.SetProp("_MolGRReconstructionDiagnostics", diagnostics.as_json())
    return rdmol


def _should_return_suspicious_on_reconstruction_failure(config: MolGRConfig) -> bool:
    """Read the single-molecule failure policy from ``config.interface``.

    Parameters
    ----------
    config : MolGRConfig
        Configuration used for the current reconstruction.

    Returns
    -------
    bool
        True for ``"return_suspicious"`` and False for ``"raise"``.

    Raises
    ------
    ValueError
        The configured policy has an unrecognized value.

    Examples
    --------
    >>> from molgr import MolGRConfig
    >>> from molgr.interface import _should_return_suspicious_on_reconstruction_failure
    >>> config = MolGRConfig()
    >>> config.interface.reconstruction_failure_policy = "return_suspicious"
    >>> _should_return_suspicious_on_reconstruction_failure(config)
    True
    """
    policy = config.interface.reconstruction_failure_policy
    if policy == "return_suspicious":
        return True
    if policy == "raise":
        return False
    raise ValueError(f"Unknown reconstruction failure policy: {policy!r}")


def _handle_reconstruction_failure(
    xyz_block: str,
    *,
    config: MolGRConfig,
    diagnostics: ReconstructionDiagnostics | None = None,
) -> Chem.Mol:
    r"""Apply the configured policy when a backend produces no candidate.

    Parameters
    ----------
    xyz_block : str
        Original coordinates used to perceive a fallback graph if requested.
    config : MolGRConfig
        Supplies ``interface.reconstruction_failure_policy``.
    diagnostics : ReconstructionDiagnostics, optional
        Backend explanation. A missing record receives the generic
        ``NO_VALID_RECONSTRUCTION`` code.

    Returns
    -------
    Chem.Mol
        A marked, initial-perception graph under the ``"return_suspicious"`` policy.

    Raises
    ------
    ReconstructionError
        Under the default ``"raise"`` policy. Its ``diagnostics`` carries the reason.
    ValueError
        The configured failure policy has an unrecognized value.
    OSError
        Open Babel could not parse the XYZ frame while building the fallback.

    Examples
    --------
    >>> from molgr import MolGRConfig
    >>> from molgr.interface import _handle_reconstruction_failure
    >>> config = MolGRConfig()
    >>> config.interface.reconstruction_failure_policy = "return_suspicious"
    >>> mol = _handle_reconstruction_failure("1\nhelium\nHe 0 0 0\n", config=config)
    >>> mol.GetProp("_MolGRReconstructionFailureCode")
    'NO_VALID_RECONSTRUCTION'
    """
    resolved_diagnostics = diagnostics or ReconstructionDiagnostics(
        code=ReconstructionFailureCode.NO_VALID_RECONSTRUCTION,
        stage="reconstruction",
        backend="unknown",
        message="The reconstruction backend returned no molecule.",
    )
    if _should_return_suspicious_on_reconstruction_failure(config):
        return _suspicious_rdmol_from_input_xyz(xyz_block, resolved_diagnostics)
    raise ReconstructionError(resolved_diagnostics)


def _diagnostics_from_exception(exc: BaseException, *, backend: str) -> ReconstructionDiagnostics:
    """Recover a backend failure record for use by the public interface.

    Parameters
    ----------
    exc : BaseException
        Exception caught while calling the reconstruction backend.
    backend : str
        Backend name to record when wrapping an exception, usually ``"cpp"``
        or ``"python"``.

    Returns
    -------
    ReconstructionDiagnostics
        The original ``exc.diagnostics`` for a ``ReconstructionError``. Other
        exceptions produce a ``BACKEND_EXCEPTION`` record with the original
        exception type and message.

    Examples
    --------
    >>> from molgr.interface import _diagnostics_from_exception
    >>> diag = _diagnostics_from_exception(RuntimeError("search failed"), backend="cpp")
    >>> diag.code.value, diag.cause_type, diag.cause_message
    ('BACKEND_EXCEPTION', 'RuntimeError', 'search failed')
    """
    if isinstance(exc, ReconstructionError):
        return exc.diagnostics
    return ReconstructionDiagnostics(
        code=ReconstructionFailureCode.BACKEND_EXCEPTION,
        stage="reconstruction",
        backend=backend,
        message=f"The {backend} reconstruction backend raised an exception.",
        cause_type=type(exc).__name__,
        cause_message=str(exc),
    )


def _cpp_reconstruction_diagnostics() -> ReconstructionDiagnostics | None:
    r"""Read the diagnostic record from the last native reconstruction on this thread.

    Read it before starting another native reconstruction on the same thread,
    because the next call resets the record.

    Returns
    -------
    ReconstructionDiagnostics or None
        Failure reported by the C++ backend. Returns None when the native
        getter is unavailable, raises an exception, or has no record.

    Examples
    --------
    A successful reconstruction clears any preceding failure on this thread.

    >>> from molgr.interface import _cpp_reconstruction_diagnostics, xyz_to_rdmol
    >>> water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
    >>> mol = xyz_to_rdmol(water, backend="cpp")
    >>> _cpp_reconstruction_diagnostics() is None
    True
    """
    getter = getattr(core.pipeline, "get_last_reconstruction_diagnostics", None)
    if getter is None:
        return None
    try:
        raw = getter()
    except Exception:
        return None
    if not raw:
        return None
    return ReconstructionDiagnostics.from_mapping(raw, backend="cpp")


def _validate_spin_multiplicity(
    xyz_block: str,
    total_charge: int,
    spin_multiplicity: int,
) -> None:
    r"""Check electron-count bounds and spin parity for one XYZ frame.

    Parameters
    ----------
    xyz_block : str
        XYZ text supplying every nuclear charge, including those of hydrogen.
    total_charge : int
        Net charge of the system. The electron count is the sum of atomic
        numbers minus this charge.
    spin_multiplicity : int
        Target ``2S + 1``. Subtracting one gives the search's unpaired-electron
        count, which must have the same parity as the total electron count.

    Returns
    -------
    None
        The requested charge and spin pass these checks.

    Raises
    ------
    ValueError
        The electron count is negative, the multiplicity is outside
        ``1 .. electron_count + 1``, or the two counts have incompatible parity.
    OSError
        Open Babel could not read the XYZ frame.

    Examples
    --------
    A neutral hydrogen atom has one electron and accepts a doublet target.

    >>> from molgr.interface import _validate_spin_multiplicity
    >>> _validate_spin_multiplicity("1\nhydrogen\nH 0 0 0\n", 0, 2)
    """

    if spin_multiplicity < 1:
        raise ValueError("spin_multiplicity must be >= 1")

    omol = pybel.readstring("xyz", xyz_block)
    total_electrons = sum(int(atom.atomicnum) for atom in omol.atoms) - total_charge
    if total_electrons < 0:
        raise ValueError(
            f"total_charge={total_charge} leaves a negative total electron count "
            f"({total_electrons})"
        )
    if spin_multiplicity > total_electrons + 1:
        raise ValueError(
            f"spin_multiplicity={spin_multiplicity} is impossible for "
            f"{total_electrons} total electrons; the maximum is {total_electrons + 1}"
        )
    if total_electrons % 2 != (spin_multiplicity - 1) % 2:
        required_parity = "odd" if total_electrons % 2 == 0 else "even"
        raise ValueError(
            f"spin_multiplicity={spin_multiplicity} is impossible for "
            f"{total_electrons} total electrons; the multiplicity must be {required_parity}"
        )


def _validate_request(
    xyz_block: str, total_charge: int, spin_multiplicity: int, backend: str
) -> None:
    r"""Validate a single-frame request and label input errors for the caller.

    Parameters
    ----------
    xyz_block : str
        One XYZ frame with all atoms, including hydrogens, in angstroms.
    total_charge : int
        Net charge used to calculate the total electron count.
    spin_multiplicity : int
        Requested ``2S + 1`` for the entire frame.
    backend : str
        Name attached to any diagnostic raised during validation.

    Returns
    -------
    None
        The input passed parsing and electronic-target checks.

    Raises
    ------
    ReconstructionError
        Inspect ``exc.diagnostics.code`` for ``INVALID_XYZ`` on a parse failure
        or ``INVALID_ELECTRONIC_TARGET`` for an incompatible charge or spin.

    Examples
    --------
    >>> from molgr import ReconstructionError
    >>> from molgr.interface import _validate_request
    >>> try:
    ...     _validate_request("1\nhydrogen\nH 0 0 0\n", 0, 1, "python")
    ... except ReconstructionError as exc:
    ...     print(exc.diagnostics.code.value, exc.diagnostics.backend)
    INVALID_ELECTRONIC_TARGET python
    """
    try:
        _validate_spin_multiplicity(xyz_block, total_charge, spin_multiplicity)
    except OSError as exc:
        diagnostics = ReconstructionDiagnostics(
            code=ReconstructionFailureCode.INVALID_XYZ,
            stage="input.parse",
            backend=backend,
            message="The XYZ block could not be parsed by Open Babel.",
            cause_type=type(exc).__name__,
            cause_message=str(exc),
        )
        raise ReconstructionError(diagnostics) from exc
    except ValueError as exc:
        diagnostics = ReconstructionDiagnostics(
            code=ReconstructionFailureCode.INVALID_ELECTRONIC_TARGET,
            stage="input.electronic_state",
            backend=backend,
            message=str(exc),
        )
        raise ReconstructionError(diagnostics) from exc


def _finalize_rdmol(
    rdmol: Chem.Mol,
    xyz_block: str,
    *,
    backend: Literal["cpp", "python"],
    make_dative_bonds: bool,
    make_stereochemistry: bool,
    config: MolGRConfig,
    kekulize: bool = True,
    geometry_cache: _CoordinationCache | None = None,
    localized_radicals: dict[int, int] | None = None,
) -> Chem.Mol:
    r"""Apply coordination, stereo and output validation to a reconstructed graph.

    Parameters
    ----------
    rdmol : Chem.Mol
        Backend graph with explicit atoms and a conformer in XYZ atom order.
    xyz_block : str
        Original XYZ text used to rebuild an initial-perception graph on failure.
    backend : {"cpp", "python"}
        Backend name to include in failure diagnostics.
    make_dative_bonds : bool
        Infer metal coordination contacts before assigning stereo.
    make_stereochemistry : bool
        Perceive stereo from the conformer. Both settings refresh aromaticity.
    config : MolGRConfig
        Controls coordination, SMILES round-trip validation and failure handling.
    kekulize : bool, default True
        Retain localized integer bond orders. False allows RDKit aromatic bonds.
    geometry_cache : dict, optional
        Reuse geometry-only coordination neighborhoods within a ranked call.
    localized_radicals : dict of int to int, optional
        Nonzero RDKit radical counts by atom index from the pristine template.
        Missing indices have zero radicals. An empty mapping is valid.
        Only supplied for a fresh localized candidate with stereo and
        coordination disabled.

    Returns
    -------
    Chem.Mol
        The finalized graph, or the marked fallback allowed by the configuration.
        This operation can edit the argument in place or return a new molecule.

    Raises
    ------
    ReconstructionError
        RDKit post-processing or the requested SMILES graph check failed and
        the failure policy is ``"raise"``.
    ValueError
        A failure occurred and the configured failure policy is unrecognized.
    OSError
        Open Babel could not read the XYZ frame while building a fallback.

    Examples
    --------
    Finalize a graph from the Python backend with its explicit hydrogens.

    >>> from molgr import MolGRConfig
    >>> from molgr.fallback import xyz2omol
    >>> from molgr.interface import _finalize_rdmol
    >>> from molgr.utils.converter import pybel_to_rdmol
    >>> water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
    >>> graph = pybel_to_rdmol(xyz2omol(water, 0, 0))
    >>> mol = _finalize_rdmol(
    ...     graph,
    ...     water,
    ...     backend="python",
    ...     config=MolGRConfig(),
    ...     make_dative_bonds=False,
    ...     make_stereochemistry=True,
    ... )
    >>> mol.GetNumAtoms(), mol.GetNumBonds(), mol.GetConformer().Is3D()
    (3, 2, True)
    """
    try:
        if make_dative_bonds:
            if geometry_cache is None:
                rdmol = make_dative_bond(rdmol, config=config)
            else:
                rdmol = _make_dative_bond(rdmol, config=config, geometry_cache=geometry_cache)

        if localized_radicals is not None and not make_stereochemistry:
            # Template conversion already supplied smilesSymbol and disabled implicit H.
            _refresh_localized_candidate(rdmol, localized_radicals)
        else:
            for atom_idx in range(rdmol.GetNumAtoms()):
                rd_atom = rdmol.GetAtomWithIdx(atom_idx)
                rd_atom.SetNoImplicit(True)
            if make_stereochemistry:
                rdmol = restore_stereochemistry(rdmol, kekulize=kekulize)
            else:
                refresh_rdkit_aromaticity(rdmol, kekulize=kekulize)
            normalize_smiles_hydrogens(rdmol)
        if config.interface.require_smiles_roundtrip:
            # Stereo belongs to the input coordinates. Toolkit SMILES stereo
            # limitations must not reject or rewrite those assignments.
            validate_smiles_roundtrip(rdmol, kekulize=kekulize)
    except Exception as exc:
        roundtrip_failed = isinstance(exc, SmilesRoundtripError)
        diagnostics = ReconstructionDiagnostics(
            code=(
                ReconstructionFailureCode.SMILES_ROUNDTRIP_FAILED
                if roundtrip_failed
                else ReconstructionFailureCode.RDKIT_POSTPROCESS_FAILED
            ),
            stage="rdkit.smiles_roundtrip" if roundtrip_failed else "rdkit.postprocess",
            backend=backend,
            message=(
                "The reconstructed molecule cannot round trip through RDKit SMILES with explicit hydrogens retained."
                if roundtrip_failed
                else "RDKit post-processing failed after graph reconstruction."
            ),
            details=exc.details if isinstance(exc, SmilesRoundtripError) else {},
            cause_type=type(exc).__name__,
            cause_message=str(exc),
        )
        if _should_return_suspicious_on_reconstruction_failure(config):
            return _suspicious_rdmol_from_input_xyz(xyz_block, diagnostics)
        raise ReconstructionError(diagnostics) from exc
    return rdmol


def xyz_to_rdmol(
    xyz_block: str,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    *,
    backend: Literal["cpp", "python"] = "cpp",
    make_dative_bonds: bool = True,
    make_stereochemistry: bool = True,
    kekulize: bool = True,
    config: MolGRConfig | None = None,
) -> Chem.Mol:
    r"""Reconstruct an explicit-hydrogen RDKit molecule from one XYZ frame.

    Parameters
    ----------
    xyz_block : str
        Contents of one XYZ frame: atom count, comment line, then one
        ``element x y z`` row per atom in angstroms. Include all hydrogens.
        Supply charge and spin as arguments even if they appear in the comment.
    total_charge : int, default 0
        Net charge of the entire system, including metals, ligands and any
        disconnected fragments. Positive values remove electrons.
    spin_multiplicity : int, default 1
        Total spin multiplicity ``2S + 1``. The search assigns
        ``spin_multiplicity - 1`` unpaired electrons (0 for a singlet, 1 for
        a doublet). A singlet target therefore cannot specify a pair of
        antiferromagnetically coupled local radicals.
    backend : {"cpp", "python"}, default "cpp"
        Run the compiled reconstruction pipeline or its Python reference
        implementation. Both return an RDKit molecule.
    make_dative_bonds : bool, default True
        Infer additional metal–ligand contacts using the reconstructed donor
        states and 3D geometry. The explicit ligand bonds orient localized
        lone pairs, for example the open face of a phosphine or the two
        possible donor directions of an ether. A bridging donor can acquire
        contacts to several visible metals. False skips this post-processing.
    make_stereochemistry : bool, default True
        Assign stereochemistry from the supplied coordinates after coordination
        processing. False skips this 3D assignment step.
    kekulize : bool, default True
        Return localized integer bond orders, including alternating single and
        double bonds in aromatic rings. Set False for RDKit aromatic bond types.
    config : MolGRConfig, optional
        None uses the package-level ``molgr.CONFIG``. Pass a fresh
        ``MolGRConfig()`` for per-call settings. Set
        ``config.interface.reconstruction_failure_policy = "return_suspicious"``
        to inspect failed reconstructions. To check atom and bond labels after
        writing and reading explicit-H SMILES, set
        ``config.interface.require_smiles_roundtrip = True`` (default False).

    Returns
    -------
    Chem.Mol
        On success, the inferred graph with explicit H atoms, input atom order
        and a conformer carrying the XYZ geometry. With failure policy
        ``"return_suspicious"``, a backend or post-processing failure can instead
        return Open Babel's initial perception. Inspect
        ``mol.HasProp("_MolGRReconstructionDiagnostics")`` to identify it.

    Raises
    ------
    ReconstructionError
        The XYZ input cannot be parsed, or the charge and multiplicity imply
        an impossible electron count or parity. These errors precede fallback.
        With the default failure policy, reconstruction, conversion and
        post-processing failures also raise this exception. Inspect
        ``exc.diagnostics.code`` and ``exc.diagnostics.stage`` for the cause.
    ValueError
        An unknown backend or an unrecognized failure policy was selected.
    RuntimeError
        Called in a forked child after MolGR was imported in the parent.
        Use the multiprocessing ``spawn`` start method in that case.

    Examples
    --------
    Reconstruct a square-planar tetrachloroplatinate(II) ion from idealized
    coordinates in angstroms. Supply charge -2 and singlet multiplicity.

    >>> from rdkit import Chem
    >>> from molgr.interface import xyz_to_rdmol
    >>> xyz = "5\n[PtCl4]2-\nPt 0 0 0\nCl 2.3 0 0\nCl 0 2.3 0\nCl -2.3 0 0\nCl 0 -2.3 0\n"
    >>> mol = xyz_to_rdmol(xyz, total_charge=-2, spin_multiplicity=1)
    >>> mol.GetNumAtoms(), mol.GetNumBonds(), mol.GetConformer().Is3D()
    (5, 4, True)
    >>> Chem.GetFormalCharge(mol), mol.GetAtomWithIdx(0).GetFormalCharge()
    (-2, 2)

    The ion has 148 electrons. Requesting a doublet fails input validation
    before either backend runs.

    >>> from molgr import ReconstructionError
    >>> try:
    ...     xyz_to_rdmol(xyz, total_charge=-2, spin_multiplicity=2)
    ... except ReconstructionError as exc:
    ...     print(exc.diagnostics.code.value, exc.diagnostics.stage)
    INVALID_ELECTRONIC_TARGET input.electronic_state
    """
    ensure_current_process("molgr.xyz_to_rdmol")
    resolved_config = CONFIG if config is None else config
    _validate_request(xyz_block, total_charge, spin_multiplicity, backend)
    total_radical_electrons = spin_multiplicity - 1
    if backend == "cpp":
        try:
            moldata = core.pipeline.reconstruct_with_metals.xyz2omol(
                xyz_block,
                total_charge,
                total_radical_electrons,
                config=resolved_config,
            )
        except Exception as exc:
            diagnostics = _diagnostics_from_exception(exc, backend="cpp")
            if _should_return_suspicious_on_reconstruction_failure(resolved_config):
                return _suspicious_rdmol_from_input_xyz(xyz_block, diagnostics)
            raise ReconstructionError(diagnostics) from exc
        if moldata is None:
            return _handle_reconstruction_failure(
                xyz_block,
                config=resolved_config,
                diagnostics=_cpp_reconstruction_diagnostics(),
            )
        try:
            rdmol = mol_data_to_rdkit(moldata)
        except Exception as exc:
            diagnostics = ReconstructionDiagnostics(
                code=ReconstructionFailureCode.RDKIT_POSTPROCESS_FAILED,
                stage="rdkit.conversion",
                backend="cpp",
                message="The C++ molecule could not be converted to an RDKit molecule.",
                cause_type=type(exc).__name__,
                cause_message=str(exc),
            )
            if _should_return_suspicious_on_reconstruction_failure(resolved_config):
                return _suspicious_rdmol_from_input_xyz(xyz_block, diagnostics)
            raise ReconstructionError(diagnostics) from exc
    elif backend == "python":
        diagnostic_holder: dict[str, object] = {}
        try:
            omol = xyz2omol(
                xyz_block,
                total_charge,
                total_radical_electrons,
                config=resolved_config,
                _diagnostics=diagnostic_holder,
            )
        except Exception as exc:
            diagnostics = (
                ReconstructionDiagnostics.from_mapping(
                    diagnostic_holder,
                    backend="python",
                )
                if diagnostic_holder
                else _diagnostics_from_exception(exc, backend="python")
            )
            if _should_return_suspicious_on_reconstruction_failure(resolved_config):
                return _suspicious_rdmol_from_input_xyz(xyz_block, diagnostics)
            raise ReconstructionError(diagnostics) from exc
        if omol is None:
            diagnostics = ReconstructionDiagnostics.from_mapping(
                diagnostic_holder,
                backend="python",
            )
            return _handle_reconstruction_failure(
                xyz_block,
                config=resolved_config,
                diagnostics=diagnostics,
            )
        try:
            rdmol = pybel_to_rdmol(omol)
        except Exception as exc:
            diagnostics = ReconstructionDiagnostics(
                code=ReconstructionFailureCode.RDKIT_POSTPROCESS_FAILED,
                stage="rdkit.conversion",
                backend="python",
                message="The Python molecule could not be converted to an RDKit molecule.",
                cause_type=type(exc).__name__,
                cause_message=str(exc),
            )
            if _should_return_suspicious_on_reconstruction_failure(resolved_config):
                return _suspicious_rdmol_from_input_xyz(xyz_block, diagnostics)
            raise ReconstructionError(diagnostics) from exc
    else:
        raise ValueError(f"Unknown backend: {backend}")

    return _finalize_rdmol(
        rdmol,
        xyz_block,
        backend=backend,
        make_dative_bonds=make_dative_bonds,
        make_stereochemistry=make_stereochemistry,
        kekulize=kekulize,
        config=resolved_config,
    )


def _candidate_graph_key(mol: Chem.Mol) -> tuple:
    """Build a hashable key for deduplicating finalized candidates of one XYZ frame.

    Parameters
    ----------
    mol : Chem.Mol
        Finalized candidate with atoms in input XYZ order. Compare candidates
        produced with the same coordination and Kekulization settings.

    Returns
    -------
    tuple
        A pair of tuples. The first records atomic number, formal charge,
        unpaired electrons, lone pairs and the unresolved two-electron flag in
        atom order. The second records sorted bonds by endpoint indices and
        RDKit bond type, preserving donor-to-acceptor direction for dative bonds.
        Coordinates and stereo labels are excluded. Moving a charge or double
        bond to a different input atom can distinguish resonance contributors.

    Examples
    --------
    >>> from rdkit import Chem
    >>> from molgr.interface import _candidate_graph_key
    >>> a = Chem.MolFromSmiles("[O-][N+](=O)[O-]")
    >>> b = Chem.MolFromSmiles("O=[N+]([O-])[O-]")
    >>> _candidate_graph_key(a) == _candidate_graph_key(b)
    False
    """
    return _candidate_atom_key(mol), _candidate_bond_key(mol)


def _candidate_atom_key(mol: Chem.Mol) -> tuple:
    """Read indexed electronic labels from the delivered RDKit graph."""
    atoms = []
    for index in range(mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(index)
        atoms.append(
            (
                atom.GetAtomicNum(),
                atom.GetFormalCharge(),
                get_atom_unpaired_electrons(atom),
                get_atom_lone_pair_count(atom),
                has_atom_unresolved_two_electron_center(atom),
            )
        )
    return tuple(atoms)


def _candidate_bond_key(mol: Chem.Mol) -> tuple:
    """Read all final bond labels, keeping dative edges directed."""
    bonds = []
    for index in range(mol.GetNumBonds()):
        bond = mol.GetBondWithIdx(index)
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        kind = bond.GetBondType()
        if kind != Chem.BondType.DATIVE and a > b:
            a, b = b, a
        bonds.append((a, b, int(kind)))
    return tuple(sorted(bonds))


# One-edge queries return endpoint pairs without creating a Python Bond for
# every edge. Only use the result when the four queries cover the entire graph.
_INTEGER_BOND_QUERIES = tuple(Chem.MolFromSmarts(f"*{symbol}*") for symbol in "-=#$")


def _integer_bond_key(mol: Chem.Mol) -> tuple:
    """Read finalized integer bond types in batches and order by atom index.

    Each query has two wildcard atoms and one exact bond type. Unique
    matches collapse reverse orientations. The number of bonds bounds the
    matches without relying on RDKit's default match limit. For any other
    type, use the original bond reader, including its dative direction.
    """
    n = mol.GetNumBonds()
    bonds: list[tuple[int, int, int]] = []
    for kind, query in enumerate(_INTEGER_BOND_QUERIES, 1):
        if len(bonds) == n:
            break
        for a, b in mol.GetSubstructMatches(query, uniquify=True, maxMatches=n):
            bonds.append((a, b, kind) if a < b else (b, a, kind))
    if len(bonds) != n:
        return _candidate_bond_key(mol)
    bonds.sort()
    return tuple(bonds)


def _ranked_graph_key(mol: Chem.Mol, template: _RankedAtomTemplate | None) -> tuple:
    """Return the indexed final graph key before exposing the candidate to the caller."""
    if template is None:
        return _candidate_graph_key(mol)
    bonds = template.final_bond_key(mol)
    return template.final_atom_key(mol), _integer_bond_key(mol) if bonds is None else bonds


@overload
def xyz_to_rdmol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    *,
    return_score_details: Literal[False] = False,
    top_k: int | None = None,
    backend: Literal["cpp", "python"] = "cpp",
    make_dative_bonds: bool = True,
    make_stereochemistry: bool = True,
    kekulize: bool = True,
    config: MolGRConfig | None = None,
) -> Generator[Chem.Mol, None, None]:
    """Return finalized RDKit molecules when score details are omitted or False."""
    ...


@overload
def xyz_to_rdmol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    *,
    return_score_details: Literal[True],
    top_k: int | None = None,
    backend: Literal["cpp", "python"] = "cpp",
    make_dative_bonds: bool = True,
    make_stereochemistry: bool = True,
    kekulize: bool = True,
    config: MolGRConfig | None = None,
) -> Generator[RankedCandidate, None, None]:
    """Return a molecule and its selection diagnostics for each rank when True."""
    ...


@overload
def xyz_to_rdmol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    *,
    return_score_details: bool,
    top_k: int | None = None,
    backend: Literal["cpp", "python"] = "cpp",
    make_dative_bonds: bool = True,
    make_stereochemistry: bool = True,
    kekulize: bool = True,
    config: MolGRConfig | None = None,
) -> Generator[Chem.Mol, None, None] | Generator[RankedCandidate, None, None]:
    """Use the runtime value of ``return_score_details`` to select the result type."""
    ...


def xyz_to_rdmol_candidates(
    xyz_block: str,
    total_charge: int = 0,
    spin_multiplicity: int = 1,
    *,
    return_score_details: bool = False,
    top_k: int | None = None,
    backend: Literal["cpp", "python"] = "cpp",
    make_dative_bonds: bool = True,
    make_stereochemistry: bool = True,
    kekulize: bool = True,
    config: MolGRConfig | None = None,
) -> Generator[Chem.Mol | RankedCandidate, None, None]:
    r"""Return ranked, distinct molecular graphs reconstructed from one XYZ frame.

    Parameters
    ----------
    xyz_block : str
        One XYZ frame with an atom count, a comment line and one ``element x y z``
        row per atom in angstroms. Include explicit hydrogens. Supply the charge
        and multiplicity as arguments even if they appear in the comment.
    total_charge : int, default 0
        Net charge of the entire frame, including metals and disconnected fragments.
    spin_multiplicity : int, default 1
        Total spin multiplicity ``2S + 1``. Each candidate must account for
        ``spin_multiplicity - 1`` unpaired electrons across all atoms.
    return_score_details : bool, default False
        Set True to pair each molecule with the diagnostics from the round that
        selected it. Read ``details.selection_key`` for the ordered comparison
        terms, ``details.score`` for the ligand force-field score, and
        ``details.trace.metal_states`` for the per-metal electronic assignments.
    top_k : int or None, default None
        Maximum number of distinct, valid graphs to return. Supply a positive
        integer to stop after that many graphs, or None for every valid graph
        generated within the configured search. The result can be shorter than k.
    backend : {"cpp", "python"}, default "cpp"
        Use the compiled pipeline or the Python reference implementation.
    make_dative_bonds : bool, default True
        Infer metal–ligand coordination contacts before comparing output graphs.
    make_stereochemistry : bool, default True
        Assign stereo from the input coordinates after coordination processing.
    kekulize : bool, default True
        Localize aromatic bond orders. Set False to retain RDKit aromatic bonds.
    config : MolGRConfig, optional
        None uses ``molgr.CONFIG``. Pass a ``MolGRConfig()`` to set per-call search
        limits and output checks. Set ``interface.require_smiles_roundtrip = True``
        to skip candidates that fail explicit-H SMILES readback (default False).

    Returns
    -------
    Generator of Chem.Mol or RankedCandidate
        In rank order, finalized graphs with explicit H atoms, input atom order
        and a conformer. With ``return_score_details=True``, each named tuple
        unpacks as ``(mol, details)``. In the ``CandidateScoreDetails`` dataclass,
        ``rank`` counts distinct accepted graphs from 1. ``selection_round`` also counts
        earlier duplicates and rejected graphs. Suspicious fallbacks are skipped
        under either failure policy. If no graph passes, iteration yields nothing.

    Raises
    ------
    ValueError
        The backend is unknown or ``top_k`` is neither None nor a positive
        built-in integer (booleans are rejected).
    ReconstructionError
        The XYZ frame cannot be parsed, the electronic target is impossible,
        or the backend raises during the search. Inspect ``exc.diagnostics``.
    RuntimeError
        The call runs in a forked child after MolGR was imported in the parent.
        Use the multiprocessing ``spawn`` start method in that case.

    Notes
    -----
    The backend searches the pool and selects the initial winner before returning.
    Iteration advances the raw ranking, exports and finalizes graphs until it yields
    ``top_k`` distinct valid graphs or exhausts the pool. The generator can
    be consumed once. Close it to release pending rank state early. Use ``list(...)`` for indexing or repeated traversal.

    For metals, the search keeps ligand alternatives in the first successful
    search layer. In each round, MolGR selects a ligand graph for each remaining
    metal assignment and compares the representatives using its metal selection
    rules. The terminal nitrosyl geometry penalty comes first within a metal
    assignment. Across representatives it follows structural discordance and
    precedes the charge-margin flag. All rounds use the first-round charge
    references grouped by ligand occupation and aromaticity. Structural conflicts
    and topology deficits can still depend on the remaining competitors.
    Metal-free graphs use the organic selection keys.
    Assignments that place a charge or a bond order on different indexed XYZ
    atoms can occupy separate ranks, including resonance contributors.

    Examples
    --------
    Inspect the first two electronic assignments for neutral, doublet CuCl2.
    Each record identifies the Cu atom by its zero-based index in the XYZ frame.

    >>> from molgr.interface import xyz_to_rdmol_candidates
    >>> xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
    >>> rows = xyz_to_rdmol_candidates(xyz, spin_multiplicity=2, top_k=2, return_score_details=True)
    >>> for mol, details in rows:
    ...     (cu,) = details.trace.metal_states
    ...     print(details.rank, cu.atom_index, cu.formal_charge, cu.unpaired_electrons)
    1 1 2 1
    2 1 1 0

    Request only the first graph when the electronic assignments on the RDKit
    atoms are sufficient.

    >>> graphs = xyz_to_rdmol_candidates(xyz, spin_multiplicity=2, top_k=1)
    >>> next(graphs).GetAtomWithIdx(1).GetFormalCharge()
    2
    """
    ensure_current_process("molgr.xyz_to_rdmol_candidates")
    _validate_top_k(top_k)
    if backend not in ("cpp", "python"):
        raise ValueError(f"Unknown backend: {backend}")
    _validate_request(xyz_block, total_charge, spin_multiplicity, backend)
    # Finalization can happen after the caller changes its config (or CONFIG).
    cfg = deepcopy(CONFIG if config is None else config)
    snapshots: list[dict] | None = [] if return_score_details else None
    search = (
        core.pipeline.reconstruct_with_metals.xyz2omol_candidates
        if backend == "cpp"
        else xyz2omol_candidates
    )
    try:
        records = search(
            xyz_block,
            total_charge,
            spin_multiplicity - 1,
            config=cfg,
            score_details=snapshots,
            stream=True,
        )
    except Exception as exc:
        raise ReconstructionError(_diagnostics_from_exception(exc, backend=backend)) from exc

    return _finalized_candidates(
        records,
        snapshots,
        xyz_block,
        backend,
        cfg,
        top_k,
        make_dative_bonds,
        make_stereochemistry,
        kekulize,
    )


def _validate_top_k(top_k: int | None) -> None:
    if top_k is not None and (type(top_k) is not int or top_k < 1):
        raise ValueError("top_k must be a positive integer or None")


def _finalized_candidates(
    records,
    snapshots: list[dict] | None,
    xyz_block: str,
    backend: Literal["cpp", "python"],
    cfg: MolGRConfig,
    top_k: int | None,
    make_dative_bonds: bool,
    make_stereochemistry: bool,
    kekulize: bool,
) -> Generator[Chem.Mol | RankedCandidate, None, None]:
    """Advance raw ranks until k distinct finalized graphs have passed all output checks."""
    convert = mol_data_to_rdkit if backend == "cpp" else pybel_to_rdmol
    geometry_cache: _CoordinationCache | None = {} if make_dative_bonds and top_k != 1 else None
    template = (
        _RankedAtomTemplate()
        if backend == "cpp" and kekulize and not make_stereochemistry and not make_dative_bonds
        else None
    )
    seen = set()
    rank = 0
    raw = iter(records)
    del records
    selection_round = 0
    while True:
        ensure_current_process("molgr.xyz_to_rdmol_candidates")
        try:
            record = next(raw)
        except StopIteration:
            return
        except Exception as exc:
            raise ReconstructionError(_diagnostics_from_exception(exc, backend=backend)) from exc
        selection_round += 1
        try:
            prepared = template.convert(record) if template is not None else None
            if prepared is False:
                continue
            graph, radicals = prepared if prepared is not None else (convert(record), None)
            mol = _finalize_rdmol(
                graph,
                xyz_block,
                backend=backend,
                config=cfg,
                make_dative_bonds=make_dative_bonds,
                make_stereochemistry=make_stereochemistry,
                kekulize=kekulize,
                geometry_cache=geometry_cache,
                localized_radicals=radicals,
            )
        except (ReconstructionError, ValueError, RuntimeError):
            continue
        if mol.HasProp("_MolGRReconstructionStatus"):
            continue
        if top_k != 1:
            if backend == "python" and kekulize and not make_dative_bonds:
                key = _candidate_atom_key(mol), _integer_bond_key(mol)
            else:
                key = _ranked_graph_key(mol, template if prepared is not None else None)
            if (
                template is not None
                and prepared is not None
                and not cfg.interface.require_smiles_roundtrip
            ):
                template.mark_finalized()
            if key in seen:
                continue
            seen.add(key)
        rank += 1
        if rank == top_k:
            # Release the pending backend pool before suspending at the final yield.
            raw = iter(())
        if snapshots is None:
            yield mol
        else:
            details = CandidateScoreDetails._from_snapshot(
                snapshots[selection_round - 1], rank, selection_round, backend
            )
            yield RankedCandidate(mol, details)
        if rank == top_k:
            return
