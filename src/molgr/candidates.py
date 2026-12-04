"""Per-candidate diagnostics captured before output graph post-processing."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterator, Literal, Mapping, NamedTuple, Optional, Tuple, Union

from rdkit import Chem


class _DiagnosticFields(Mapping[str, Any]):
    """Support reading the keys exposed by earlier versions of the detailed API."""

    def __getitem__(self, name: str) -> Any:
        value = vars(self)[name]
        if value is None:
            raise KeyError(name)
        return value

    def __iter__(self) -> Iterator[str]:
        return (name for name, value in vars(self).items() if value is not None)

    def __len__(self) -> int:
        return sum(value is not None for value in vars(self).values())


@dataclass(frozen=True)
class _MetalAtomAssignment:
    """Electronic assignment for one metal in this candidate.

    Attributes
    ----------
    atom_index : int
        Zero-based atom position in the original XYZ frame. Pass it to mol.GetAtomWithIdx() to
        locate the same site in the finalized molecule.
    symbol : str
        Element symbol at that site.
    formal_charge : int
        Signed formal charge assigned to this metal in this graph.
    unpaired_electrons : int
        Number of unpaired electrons allocated to this metal from the total spin budget.
    """

    atom_index: int
    symbol: str
    formal_charge: int
    unpaired_electrons: int


@dataclass(frozen=True)
class _CandidateTrace:
    """State recorded by the backend when it selected this candidate.

    Attributes
    ----------
    backend : Literal['cpp', 'python']
        Implementation that produced the keys and phase histories.
    ligand_charge_target : int
        Total input charge minus the sum of the metal formal charges. Covers all detached
        nonmetal fragments together.
    ligand_unpaired_electron_target : int
        Input multiplicity minus one, less the unpaired electrons allocated to the metals.
    ligand_phase_history : Tuple[str, ...]
        Ordered stage names recorded while reconstructing the ligand graph.
    metal_phase_history : Tuple[str, ...]
        Ordered stage names recorded for this metal assignment. Empty on the metal-free path.
    metal_states : Tuple[_MetalAtomAssignment, ...]
        Per-metal assignments in the original XYZ indexing. Empty for a metal-free input.
    """

    backend: Literal["cpp", "python"]
    ligand_charge_target: int
    ligand_unpaired_electron_target: int
    ligand_phase_history: Tuple[str, ...]
    metal_phase_history: Tuple[str, ...]
    metal_states: Tuple[_MetalAtomAssignment, ...]


@dataclass(frozen=True, eq=False)
class _CandidateLigandDetails(_DiagnosticFields):
    """Measurements on the detached ligand and local terms used within one metal assignment.

    None means the term was not reported. Zero is a measured or assigned value.
    The organic key uses these measurements before output post-processing.

    Attributes
    ----------
    organic_azinium_geometry_conflict_count : int, optional
        Compact planar azinium-type rings assigned a reduced, charge-localized graph.
    organic_short_quinodiimine_geometry_conflict_count : int, optional
        Sites with two short ortho-quinodiimine C–N bonds both assigned reduced or
        outward-polarized single bonds. C++ adds this to organic key position 0. Python omits
        this ligand term.
    organic_formal_charge_absolute_sum : int, optional
        Sum of absolute formal charges over ligand atoms. Both ends of a separated ion pair
        contribute.
    organic_long_carbonyl_multiple_bond_count : int, optional
        C=O assignments at elongated carbonyl distances.
    organic_aromatic_atom_count : int, optional
        Number of ligand atoms counted as aromatic by the topology evaluator.
    organic_aromatic_ring_count : int, optional
        Number of ligand rings counted as aromatic by the topology evaluator.
    organic_aromatic_stability_score : float, optional
        Sum of aromatic-ring stability weights over qualifying aromatic systems. Larger values
        are preferred.
    organic_conjugated_atom_count : int, optional
        Atoms participating in the recognized ligand conjugation network.
    organic_conjugated_bond_count : int, optional
        Bonds participating in that network.
    organic_max_conjugated_component_size : int, optional
        Atom count of the largest connected conjugated region.
    organic_conjugation_charge_penalty : float, optional
        Half the sum of absolute ligand formal charges, subtracted from each of the three raw
        conjugation measures.
    organic_adjusted_conjugated_atom_count : float, optional
        Conjugated atom count minus the conjugation charge penalty.
    organic_adjusted_conjugated_bond_count : float, optional
        Conjugated bond count minus the same penalty.
    organic_adjusted_max_conjugated_component_size : float, optional
        Largest conjugated component size minus the same penalty.
    organic_radical_label_sum : int, optional
        Sum of explicit unpaired-electron labels on the ligand atoms.
    organic_excess_radical_labels : int, optional
        Positive part of the radical label sum minus the ligand unpaired-electron target.
    organic_hyperconjugative_donor_count : int, optional
        Distinct donor atoms participating in recognized hyperconjugative contacts.
    organic_hyperconjugation_score : int, optional
        Attached donor hydrogens summed over qualifying donor–acceptor contacts. Enters the
        organic key with a minus sign.
    organic_core_score : float, optional
        UFF energy of the detached ligand graph at the supplied geometry, in kJ/mol.
    nitrosyl_geometry_penalty : float, optional
        Local penalty for the charge assigned to geometry-supported terminal N-bound NO. First
        comparison within a metal assignment.
    metal_discordance_sulfur_bond_geometry_count : float, optional
        Local sulfur bond-order conflicts with chelate geometry. Compared after the first three
        organic terms.
    metal_discordance_unsaturated_organic_cation_count : float, optional
        Unsupported electron-deficient positive nonmetal sites. Compared after sulfur geometry
        and before the rest of the organic key.
    metal_discordance_structural_count : float, optional
        Local structural penalty used to break a full organic-key tie within one metal
        assignment. The metal record reports a separate value after comparison with other
        representatives.
    """

    metal_discordance_structural_count: Optional[float] = None
    metal_discordance_sulfur_bond_geometry_count: Optional[float] = None
    metal_discordance_unsaturated_organic_cation_count: Optional[float] = None
    nitrosyl_geometry_penalty: Optional[float] = None
    organic_adjusted_conjugated_atom_count: Optional[float] = None
    organic_adjusted_conjugated_bond_count: Optional[float] = None
    organic_adjusted_max_conjugated_component_size: Optional[float] = None
    organic_aromatic_atom_count: Optional[int] = None
    organic_aromatic_ring_count: Optional[int] = None
    organic_aromatic_stability_score: Optional[float] = None
    organic_azinium_geometry_conflict_count: Optional[int] = None
    organic_conjugated_atom_count: Optional[int] = None
    organic_conjugated_bond_count: Optional[int] = None
    organic_conjugation_charge_penalty: Optional[float] = None
    organic_core_score: Optional[float] = None
    organic_excess_radical_labels: Optional[int] = None
    organic_formal_charge_absolute_sum: Optional[int] = None
    organic_hyperconjugation_score: Optional[int] = None
    organic_hyperconjugative_donor_count: Optional[int] = None
    organic_long_carbonyl_multiple_bond_count: Optional[int] = None
    organic_max_conjugated_component_size: Optional[int] = None
    organic_radical_label_sum: Optional[int] = None
    organic_short_quinodiimine_geometry_conflict_count: Optional[int] = None


@dataclass(frozen=True, eq=False)
class _CandidateMetalDetails(_DiagnosticFields):
    """Diagnostics for the comparison between metal-assignment representatives.

    A round contains one representative per remaining combination. Fields described
    as round maxima, deficits or matched-partner conflicts
    can change for a fixed assignment when representatives change. Local measurements
    refer to this graph at the given coordinates. None means the backend did not
    report the term. A zero conflict count can mean no eligible partner was present.

    Attributes
    ----------
    combination_index : int, optional
        Zero-based enumeration index of the metal-state combination in this search layer. Groups
        ligand alternatives and breaks final metal-key ties.
    metal_assignment_rank : float, optional
        Metal-state preference penalty used during enumeration within a ligand charge/spin
        target. Smaller values are retained first when the search is bounded.
    metal_atom_count : int, optional
        Number of metal atoms in the input when reported by the backend.
    metal_discordance_count : float, optional
        Final weighted structural discordance for this round, including applicable exemptions
        and partner-dependent conflicts. The first term of the metal selection key.
    metal_discordance_structural_count : float, optional
        Structural subtotal after round-specific adjustments. It currently supplies the total
        discordance. Several fields below subdivide or discount the same contribution.
    nitrosyl_geometry_site_count : int, optional
        Number of terminal N-bound NO sites meeting the geometry criteria.
    nitrosyl_geometry_penalty : float, optional
        Local sum of geometry weight times ((NO charge − 1)/2) squared over qualifying sites.
        Key position 1. When structural discordance ties, smaller values rank first,
        ahead of the charge-margin comparison. Higher-penalty graphs can appear at later ranks.
    nitrosonium_redistribution_exception : int, optional
        Round-dependent unit discount when a matched M(II)/NO− alternative supports M(0)/NO+
        with the other ligand assignments preserved.
    metal_nitrosonium_formal_charge_exemption : float, optional
        Local discount for formal-charge discordance explained by resolved terminal NO+ at a
        negative metal.
    organic_charge_localization_penalty : float, optional
        Net ligand localization cost after local charge cancellation, polarity penalties and the
        coordinated-anion credit, floored at zero. Compared to the first-round reference for this ligand group.
    organic_charge_localization_component_cancellation : float, optional
        Amount removed by cancellation of signed penalties among connected charged sites.
    organic_charge_localization_polarity_inversion_penalty : float, optional
        Extra cost for eligible bonded ion pairs with positive charge on the more
        electronegative atom.
    organic_coordinated_anion_charge_credit : float, optional
        Localization cost credited to eligible closed-shell, metal-visible N/O/S anions in a
        geometry-supported nitrosyl complex.
    organic_charge_localization_reference_combination_index : int, optional
        Enumeration index of the first-round representative that supplies the fixed reference.
    organic_charge_localization_reference_penalty : float, optional
        Penalty of the first-round reference for this ligand group, retained together with its
        metal formal charges even after its graph has left the pool.
    organic_charge_localization_margin_difference : float, optional
        Positive part of this candidate’s penalty minus the fixed reference penalty.
    organic_charge_localization_selection_margin : float, optional
        Nonnegative configured tolerance applied to the difference. Fixed for a given
        configuration.
    organic_charge_localization_reference_metal_valence_max_delta : int, optional
        Largest absolute formal-charge difference on corresponding metal sites between this
        assignment and the first-round reference.
    organic_charge_localization_metal_valence_jump_exceeded : bool or int, optional
        True (or 1) when the penalty difference is positive and the maximum metal charge change
        from the reference exceeds two.
    organic_charge_localization_margin_exceeded : bool or int, optional
        Comparison flag at key position 2. Set for a positive difference reaching the
        tolerance (absolute tolerance 1e−12), exceeding it, or triggering the metal-valence jump
        rule.
    organic_radical_localization_penalty : float, optional
        Sum of ligand atom penalties for the location of unpaired electrons in their bonding
        environments. Lower is preferred at key position 8.
    organic_singlet_two_electron_center_count : int, optional
        Resolved ligand singlet two-electron centers in this ligand assignment.
    organic_visible_singlet_carbene_count : int, optional
        Number of resolved carbon singlet centers visible to a metal.
    organic_conjugated_atom_count : int, optional
        Raw conjugated atom count of this representative’s ligand.
    organic_conjugated_bond_count : int, optional
        Raw conjugated bond count of this representative’s ligand.
    organic_max_conjugated_component_size : int, optional
        Atom count of the ligand’s largest conjugated region.
    organic_aromatic_atom_count : int, optional
        Raw aromatic atom count used in topology deficits.
    organic_aromatic_ring_count : int, optional
        Raw aromatic ring count used in topology deficits.
    organic_aromatic_stability_score : float, optional
        Ligand aromatic stability score used for the round stability deficit.
    organic_hyperconjugative_donor_count : int, optional
        Distinct ligand donors in recognized hyperconjugative contacts.
    organic_hyperconjugation_score : int, optional
        Ligand hyperconjugation score used to calculate the round deficit.
    metal_discordance_max_conjugated_atom_count : int, optional
        Largest conjugated atom count among all current representatives, before filtering.
    metal_discordance_max_conjugated_bond_count : int, optional
        Largest conjugated bond count in that pool.
    metal_discordance_max_aromatic_atom_count : int, optional
        Largest aromatic atom count in that pool.
    metal_discordance_max_aromatic_ring_count : int, optional
        Largest aromatic ring count in that pool.
    metal_discordance_max_aromatic_stability_score : float, optional
        Largest aromatic stability score in that pool (baseline zero).
    organic_hyperconjugation_max_score : int, optional
        Largest ligand hyperconjugation score in that pool.
    metal_discordance_conjugated_atom_deficit_count : int, optional
        Round maximum minus this ligand’s raw conjugated atom count, floored at zero.
    metal_discordance_conjugated_bond_deficit_count : int, optional
        Shortfall in raw conjugated bonds from the round maximum.
    metal_discordance_aromatic_atom_deficit_count : int, optional
        Shortfall in aromatic atoms from the round maximum.
    metal_discordance_aromatic_ring_deficit_count : int, optional
        Shortfall in aromatic rings from the round maximum.
    metal_discordance_aromatic_stability_deficit : float, optional
        Shortfall in aromatic stability from the round maximum.
    organic_hyperconjugation_deficit : int, optional
        Shortfall in hyperconjugation score from the round maximum.
    metal_discordance_high_zinc_valence_count : int, optional
        Zn sites assigned above +2. Adds to structural discordance and breaks late ties at key
        position 10.
    metal_discordance_inner_visible_diradical_count : int, optional
        Penalized ligand diradical sites within the accessible inner coordination sphere.
    metal_discordance_excess_visible_singlet_two_electron_center_count : int, optional
        Visible singlet two-electron centers in excess of the number of metals, floored at zero.
    metal_discordance_bent_cumulated_ring_allene_count : int, optional
        Bent cyclic cumulene conflicts, including visible centers penalized when a competing
        aromatic assignment exists.
    metal_visible_bent_allene_aromatic_alternative_count : int, optional
        Portion of the bent-allene count activated by an eligible aromatic representative in
        this round.
    metal_discordance_outer_or_invisible_adjacent_double_charge_count : int, optional
        Bonds between like-charged ligand atoms where at least one endpoint is outside the
        visible inner sphere, after resonance exemptions.
    metal_discordance_outer_or_invisible_adjacent_same_sign_double_charge_count : int, optional
        Subset of those bonds with endpoint charges of the same sign as the nearby nonzero metal
        charge used for classification.
    metal_discordance_outer_or_invisible_adjacent_opposite_sign_double_charge_count : int, optional
        Subset with both endpoint charges opposite in sign to that metal.
    metal_discordance_outer_or_invisible_adjacent_unknown_metal_sign_double_charge_count : int, optional
        Subset for which a reference metal charge sign could not be assigned.
    metal_discordance_inner_visible_adjacent_carbanion_pair_count : int, optional
        Adjacent visible inner-sphere carbon atoms carrying like formal charges.
    metal_discordance_inner_visible_conjugated_carbanion_pair_count : int, optional
        Nonadjacent visible like-charged carbons joined through a conjugated bridge, after
        coordination exemptions.
    metal_discordance_inner_visible_same_sign_charge_count : int, optional
        Penalized metal–donor contacts with like charges, or a positive donor at a neutral
        metal, before donor weighting.
    metal_discordance_inner_visible_cationic_donor_count : int, optional
        Subset receiving the reduced weight for cationic paired-electron donors.
    metal_discordance_inner_visible_same_sign_charge_penalty : float, optional
        Weighted same-sign charge contribution after the cationic-donor discount.
    metal_discordance_negative_metal_count : int, optional
        Sum of absolute penalized negative metal charges after exemptions. A charge of −2 can
        contribute two.
    metal_discordance_negative_metal_penalty : float, optional
        Weighted contribution of those negative charge units to structural discordance.
    metal_discordance_negative_metal_outer_sphere_cation_exception : bool, optional
        An outer-sphere proton supplies the countercharge exception for a negative metal.
    metal_discordance_negative_metal_positive_metal_counterion_exception : bool, optional
        A positive metal in the same system supplies the negative-metal counterion exception.
    metal_discordance_zero_valent_metals_with_organic_cation_count : int, optional
        Conflict for an uncompensated organic cation with all metals zero-valent in a
        nonpositive system.
    metal_discordance_unsaturated_organic_cation_count : int, optional
        Unsupported electron-deficient ligand cations after local compensation checks.
    metal_discordance_repeated_component_charge_asymmetry_count : int, optional
        Repeated ligand connectivity classes whose members have different net charges.
    metal_discordance_haptic_arene_reduction_count : int, optional
        Localized anionic carbons in haptically bound rings with an interrupted π system.
    metal_discordance_coordination_geometry_count : int, optional
        Conflicts between assigned metal states and their recognized donor coordination
        geometries.
    metal_discordance_short_carbonyl_reduction_count : int, optional
        Eligible short carbonyls assigned a reduced bond order near the metal.
    metal_discordance_long_dioxygen_multiple_bond_count : int, optional
        Elongated coordinated dioxygen fragments assigned a multiple O–O bond.
    metal_discordance_long_carbonyl_multiple_bond_count : int, optional
        Elongated C–O sites penalized for a carbonyl multiple bond under the metal geometry
        rules.
    metal_discordance_sulfur_bond_geometry_count : int, optional
        Localized ligand bond orders incompatible with the geometry of a sulfur-containing
        chelate.
    metal_discordance_short_quinodiimine_geometry_count : int, optional
        Local ortho-quinodiimine sites with both short C–N bonds assigned as reduced or
        polarized single bonds.
    metal_equalized_carbon_reduction_exemption_count : int, optional
        Adjacent reduced carbon pairs exempted at metal-visible, bond-equalized three-carbon
        sites.
    metal_equalized_carbon_localization_count : int, optional
        Localized alkyne assignments opposed by a reduced partner at the same equalized site in
        this round.
    metal_alkoxy_allylic_geometry_conflict_count : int, optional
        Inverted oxonium sites with a geometry-supported reduced ether partner in the pool.
    metal_amino_c5_geometry_conflict_count : int, optional
        Exocyclic iminium sites with a matched aminocyclopentadienyl or indenyl partner.
    metal_aryl_amido_nhc_geometry_conflict_count : int, optional
        Quinonoid sites opposed by a matched aromatic amido–N-heterocyclic carbene chelate.
    metal_aryl_benzyl_nhc_geometry_conflict_count : int, optional
        Exocyclic C=C assignments opposed by a matched metal-facing pyramidal benzyl anion in
        the carbene chelate.
    metal_aryl_carbenoid_geometry_conflict_count : int, optional
        Aryl carbenoid sites assigned an elongated exocyclic C=C with a supported carbene
        partner.
    metal_aryl_phenoxide_nhc_geometry_conflict_count : int, optional
        Quinonoid sites with a matched aromatic phenoxide–carbene chelate.
    metal_aryl_thiolate_nhc_geometry_conflict_count : int, optional
        Quinonoid sites with a matched aromatic thiolate–carbene chelate.
    metal_folded_ring_geometry_conflict_count : int, optional
        Folded carbon rings with a matched reduced assignment balanced by a change of metal
        charge.
    metal_formazan_geometry_conflict_count : int, optional
        Oxidized formazan sites with a geometry-matched reduced partner and compensating metal
        state.
    metal_local_cc_redox_geometry_conflict_count : int, optional
        Localized C–C redox assignments with a supported reduced partner preserving the required
        outside labels.
    metal_macrocycle_electron_conflict_count : int, optional
        Recognized 4n macrocyclic circuits with a matched 4n+2 alternative and compensating
        metal charge.
    metal_ortho_dioxygen_geometry_conflict_count : int, optional
        Quinonoid ortho-O/O sites with a matched reduced assignment on the same aryl ring.
    metal_paired_diimine_geometry_conflict_count : int, optional
        Conflicts in paired cis-diimine assignments when a compatible donor-charge alternative
        is available.
    metal_polyenamine_geometry_conflict_count : int, optional
        Iminium assignments with a matched reduced polyenamine partner at the same chain.
    metal_pyramidal_pn_geometry_conflict_count : int, optional
        Cyclic P(+)=N assignments with a matched P–N(−) partner at pyramidal phosphorus.
    metal_pyramidal_ps_geometry_conflict_count : int, optional
        P(+)=S assignments with a matched P–S(−) partner at pyramidal phosphorus.
    metal_pyramidal_pyridyl_geometry_conflict_count : int, optional
        Pyridyl charge assignments at pyramidal ring carbon sites opposed by a matched
        ring-reduced partner.
    metal_quinodiimine_geometry_conflict_count : int, optional
        Diimine assignments with a compatible reduced ortho-quinodiimine partner. This term
        depends on the pool in addition to C–N geometry.
    metal_terminal_hydrazido_geometry_conflict_count : int, optional
        Neutral isodiazene assignments with a matched terminal hydrazido partner at the same
        site.
    """

    combination_index: Optional[int] = None
    metal_alkoxy_allylic_geometry_conflict_count: Optional[int] = None
    metal_amino_c5_geometry_conflict_count: Optional[int] = None
    metal_aryl_amido_nhc_geometry_conflict_count: Optional[int] = None
    metal_aryl_benzyl_nhc_geometry_conflict_count: Optional[int] = None
    metal_aryl_carbenoid_geometry_conflict_count: Optional[int] = None
    metal_aryl_phenoxide_nhc_geometry_conflict_count: Optional[int] = None
    metal_aryl_thiolate_nhc_geometry_conflict_count: Optional[int] = None
    metal_assignment_rank: Optional[float] = None
    metal_atom_count: Optional[int] = None
    metal_discordance_aromatic_atom_deficit_count: Optional[int] = None
    metal_discordance_aromatic_ring_deficit_count: Optional[int] = None
    metal_discordance_aromatic_stability_deficit: Optional[float] = None
    metal_discordance_bent_cumulated_ring_allene_count: Optional[int] = None
    metal_discordance_conjugated_atom_deficit_count: Optional[int] = None
    metal_discordance_conjugated_bond_deficit_count: Optional[int] = None
    metal_discordance_coordination_geometry_count: Optional[int] = None
    metal_discordance_count: Optional[float] = None
    metal_discordance_excess_visible_singlet_two_electron_center_count: Optional[int] = None
    metal_discordance_haptic_arene_reduction_count: Optional[int] = None
    metal_discordance_high_zinc_valence_count: Optional[int] = None
    metal_discordance_inner_visible_adjacent_carbanion_pair_count: Optional[int] = None
    metal_discordance_inner_visible_cationic_donor_count: Optional[int] = None
    metal_discordance_inner_visible_conjugated_carbanion_pair_count: Optional[int] = None
    metal_discordance_inner_visible_diradical_count: Optional[int] = None
    metal_discordance_inner_visible_same_sign_charge_count: Optional[int] = None
    metal_discordance_inner_visible_same_sign_charge_penalty: Optional[float] = None
    metal_discordance_long_carbonyl_multiple_bond_count: Optional[int] = None
    metal_discordance_long_dioxygen_multiple_bond_count: Optional[int] = None
    metal_discordance_max_aromatic_atom_count: Optional[int] = None
    metal_discordance_max_aromatic_ring_count: Optional[int] = None
    metal_discordance_max_aromatic_stability_score: Optional[float] = None
    metal_discordance_max_conjugated_atom_count: Optional[int] = None
    metal_discordance_max_conjugated_bond_count: Optional[int] = None
    metal_discordance_negative_metal_count: Optional[int] = None
    metal_discordance_negative_metal_outer_sphere_cation_exception: Optional[bool] = None
    metal_discordance_negative_metal_penalty: Optional[float] = None
    metal_discordance_negative_metal_positive_metal_counterion_exception: Optional[bool] = None
    metal_discordance_outer_or_invisible_adjacent_double_charge_count: Optional[int] = None
    metal_discordance_outer_or_invisible_adjacent_opposite_sign_double_charge_count: Optional[
        int
    ] = None
    metal_discordance_outer_or_invisible_adjacent_same_sign_double_charge_count: Optional[int] = (
        None
    )
    metal_discordance_outer_or_invisible_adjacent_unknown_metal_sign_double_charge_count: Optional[
        int
    ] = None
    metal_discordance_repeated_component_charge_asymmetry_count: Optional[int] = None
    metal_discordance_short_carbonyl_reduction_count: Optional[int] = None
    metal_discordance_short_quinodiimine_geometry_count: Optional[int] = None
    metal_discordance_structural_count: Optional[float] = None
    metal_discordance_sulfur_bond_geometry_count: Optional[int] = None
    metal_discordance_unsaturated_organic_cation_count: Optional[int] = None
    metal_discordance_zero_valent_metals_with_organic_cation_count: Optional[int] = None
    metal_equalized_carbon_localization_count: Optional[int] = None
    metal_equalized_carbon_reduction_exemption_count: Optional[int] = None
    metal_folded_ring_geometry_conflict_count: Optional[int] = None
    metal_formazan_geometry_conflict_count: Optional[int] = None
    metal_local_cc_redox_geometry_conflict_count: Optional[int] = None
    metal_macrocycle_electron_conflict_count: Optional[int] = None
    metal_nitrosonium_formal_charge_exemption: Optional[float] = None
    metal_ortho_dioxygen_geometry_conflict_count: Optional[int] = None
    metal_paired_diimine_geometry_conflict_count: Optional[int] = None
    metal_polyenamine_geometry_conflict_count: Optional[int] = None
    metal_pyramidal_pn_geometry_conflict_count: Optional[int] = None
    metal_pyramidal_ps_geometry_conflict_count: Optional[int] = None
    metal_pyramidal_pyridyl_geometry_conflict_count: Optional[int] = None
    metal_quinodiimine_geometry_conflict_count: Optional[int] = None
    metal_terminal_hydrazido_geometry_conflict_count: Optional[int] = None
    metal_visible_bent_allene_aromatic_alternative_count: Optional[int] = None
    nitrosonium_redistribution_exception: Optional[int] = None
    nitrosyl_geometry_penalty: Optional[float] = None
    nitrosyl_geometry_site_count: Optional[int] = None
    organic_aromatic_atom_count: Optional[int] = None
    organic_aromatic_ring_count: Optional[int] = None
    organic_aromatic_stability_score: Optional[float] = None
    organic_charge_localization_component_cancellation: Optional[float] = None
    organic_charge_localization_margin_difference: Optional[float] = None
    organic_charge_localization_margin_exceeded: Optional[Union[bool, int]] = None
    organic_charge_localization_metal_valence_jump_exceeded: Optional[Union[bool, int]] = None
    organic_charge_localization_penalty: Optional[float] = None
    organic_charge_localization_polarity_inversion_penalty: Optional[float] = None
    organic_charge_localization_reference_metal_valence_max_delta: Optional[int] = None
    organic_charge_localization_reference_combination_index: Optional[int] = None
    organic_charge_localization_reference_penalty: Optional[float] = None
    organic_charge_localization_selection_margin: Optional[float] = None
    organic_conjugated_atom_count: Optional[int] = None
    organic_conjugated_bond_count: Optional[int] = None
    organic_coordinated_anion_charge_credit: Optional[float] = None
    organic_hyperconjugation_deficit: Optional[int] = None
    organic_hyperconjugation_max_score: Optional[int] = None
    organic_hyperconjugation_score: Optional[int] = None
    organic_hyperconjugative_donor_count: Optional[int] = None
    organic_max_conjugated_component_size: Optional[int] = None
    organic_radical_localization_penalty: Optional[float] = None
    organic_singlet_two_electron_center_count: Optional[int] = None
    organic_visible_singlet_carbene_count: Optional[int] = None


@dataclass(frozen=True, eq=False)
class CandidateScoreDetails(_DiagnosticFields):
    r"""How MolGR selected this graph in one round of reconstruction.

    Attributes
    ----------
    rank : int
        One-based position among distinct, accepted output graphs.
    selection_round : int
        One-based position among raw winners before conversion, output validation and
        deduplication. A gap in output round numbers means one or more raw winners were skipped.
    score : float
        UFF energy in kJ/mol of the detached ligand graph at the input geometry. Used late in
        both keys. Different metal assignments can share exactly the same energy.
    selection_key : Tuple[float, ...]
        Lexicographic key from the round in which this candidate won. For metal-free input it
        equals organic_selection_key. For metals it is the 13-term representative key defined
        below.
    organic_selection_key : Tuple[float, ...]
        The 12-term detached-ligand key defined below. For a fixed ligand graph, electronic
        target, coordinates, backend and configuration, its terms are independent of the pool.
    graph_tie_break_key : Tuple[int, ...]
        Final ligand tie-break, compared lexicographically with smaller values preferred. Stores
        ligand atom count, then (one-based ligand index, atomic number, charge, unpaired
        electrons, lone pairs, unresolved flag) per atom, then bond count and sorted (lower
        index, higher index, order) triples. Indices refer to the detached ligand.
    ligand_metrics : _CandidateLigandDetails
        Measurements and local penalties used to select this ligand within its metal assignment,
        or to rank a metal-free graph.
    metal_metrics : _CandidateMetalDetails, optional
        Current round’s structural terms, pool maxima, deficits and the fixed charge-localization
        reference. None for a metal-free graph.
    trace : _CandidateTrace
        Source backend, phase histories, electronic targets for the detached ligand, and each
        metal’s formal charge and unpaired-electron assignment.

    Notes
    -----
    Read both keys from left to right. The first unequal entry decides in
    favor of the smaller value. A minus sign reverses the preference for the
    underlying measurement. Positions below are zero-based.

    **Metal-free selection and the ligand key.** Compare ``organic_selection_key``
    first, then ``graph_tie_break_key`` on an exact tie. The organic key stores
    the following values from ``ligand_metrics`` (with ``organic_`` omitted)::

         0  azinium_geometry_conflict_count (C++ also adds short_quinodiimine_geometry_conflict_count)
         1  formal_charge_absolute_sum
         2  long_carbonyl_multiple_bond_count
         3  -aromatic_atom_count
         4  -aromatic_ring_count
         5  -aromatic_stability_score
         6  -adjusted_max_conjugated_component_size
         7  -adjusted_conjugated_atom_count
         8  -adjusted_conjugated_bond_count
         9  excess_radical_labels
        10  -hyperconjugation_score
        11  score (ligand UFF energy)

    **Choosing one ligand per metal assignment.** Group the remaining candidates
    by ``combination_index``. Within each group minimize, in order, the local
    nitrosyl penalty, the first three organic terms, sulfur geometry conflicts,
    unsupported unsaturated cations, the rest of the organic key (including UFF),
    local structural discordance and finally the ligand graph tie-break key.
    The four local terms are in ``ligand_metrics``. Only the representative of
    each group enters the comparison below.

    **Comparing metal representatives.** Minimize the tuple below from left to
    right. The nitrosyl geometry penalty is the first tie-break after structural
    discordance. Fields are from ``metal_metrics`` except for ``score``::

         0  metal_discordance_count (minimum in this round)
         1  nitrosyl_geometry_penalty
         2  organic_charge_localization_margin_exceeded (0 preferred to 1)
         3  metal_discordance_conjugated_atom_deficit_count
         4  metal_discordance_conjugated_bond_deficit_count
         5  metal_discordance_aromatic_atom_deficit_count
         6  metal_discordance_aromatic_ring_deficit_count
         7  metal_discordance_aromatic_stability_deficit
         8  organic_radical_localization_penalty
         9  organic_hyperconjugation_deficit
        10  metal_discordance_high_zinc_valence_count
        11  score (ligand UFF energy)
        12  combination_index (earlier enumeration wins)

    **Charge references by ligand group.** Each first-round representative enters two groups.
    Both match the ligand unpaired-electron target. One also matches the singlet two-electron
    center count. The other subtracts metal-visible singlet carbenes from that count and
    matches the remainder, aromatic atom count and aromatic ring count. Across representatives
    matching either group, minimize structural discordance, then localization penalty, then
    combination index. The source penalty and metal charges stay fixed after removal.
    Later ligand graphs look up their own groups. If both groups are new, the graph inherits
    the reference of the first-round representative for the same metal combination.
    Position 2 is set for a positive excess penalty that reaches the configured margin
    (absolute tolerance 1e-12), exceeds it, or accompanies a charge change of more
    than two at any corresponding metal site.

    **What can change next round.** Removing the winner can change its group's
    representative. Positions 3–7 and 9 measure shortfalls from maxima over all
    current representatives. Position 0 can change when a structural conflict
    or exemption requires a matching alternative. For the same ligand graph and metal assignment the
    nitrosyl penalty, charge reference and margin flag are fixed.

    Each record preserves the winning candidate’s evidence in its own round.
    Identifying the first term that defeated a particular competitor requires
    that competitor’s values in the same round and comparison stage. Sorting
    returned keys across rounds cannot reconstruct that comparison.

    Examples
    --------
    For neutral doublet CuCl2 the first round evaluates Cu(+2), Cu(+1) and
    Cu(0) with structural discordances of 0, 1 and 3.5. Cu(+2) wins on this
    first term. Cu(+1) wins round two despite having the same ligand UFF
    energy as Cu(+2). Its one conflict comes from assigning different charges
    to two detached Cl fragments with identical connectivity.

    >>> from molgr import xyz_to_rdmol_candidates
    >>> xyz = "3\nCuCl2\nCl -2 0 0\nCu 0 0 0\nCl 2 0 0\n"
    >>> first, second = xyz_to_rdmol_candidates(
    ...     xyz, spin_multiplicity=2, top_k=2, return_score_details=True
    ... )
    >>> d = second.details
    >>> d.rank, d.selection_round, d.trace.metal_states[0].formal_charge
    (2, 2, 1)
    >>> (
    ...     d.selection_key[0],
    ...     d.metal_metrics.metal_discordance_repeated_component_charge_asymmetry_count,
    ... )
    (1.0, 1)
    >>> first.details.selection_key[0], first.details.score == d.score
    (0.0, True)

    In the ABAGAM palladium fixture the first-round Pd(+2) representative sets
    the reference at 0.7800. After it wins and leaves the pool, the Pd(+4)
    representative still compares its penalty of 1.8086 to 0.7800 in round two
    (values rounded). Its margin flag remains 1.
    """

    rank: int
    selection_round: int
    score: float
    selection_key: Tuple[float, ...]
    organic_selection_key: Tuple[float, ...]
    graph_tie_break_key: Tuple[int, ...]
    ligand_metrics: _CandidateLigandDetails
    trace: _CandidateTrace
    metal_metrics: Optional[_CandidateMetalDetails] = None

    @classmethod
    def _from_snapshot(
        cls, snapshot: dict, rank: int, selection_round: int, backend: Literal["cpp", "python"]
    ) -> CandidateScoreDetails:
        organic_key = tuple(snapshot["organic_selection_key"])
        key = snapshot.get("selection_key", organic_key)
        if isinstance(key, str):
            # The native metal selector serializes its lexicographic key at full precision.
            *terms, combination = key.split(",")
            key = (*map(float, terms), int(combination))
        ligand = {k: v for k, v in snapshot["ligand_metrics"].items() if k.startswith("organic_")}
        metal = None
        if "metal_metrics" in snapshot:
            metal = _CandidateMetalDetails(
                **{
                    k: v
                    for k, v in snapshot["metal_metrics"].items()
                    if k.startswith(("metal_", "organic_", "nitrosyl_", "nitrosonium_"))
                    or k == "combination_index"
                }
            )
            ligand.update(snapshot["ligand_comparison"])
        trace = _CandidateTrace(
            backend=backend,
            ligand_charge_target=snapshot["ligand_charge_target"],
            ligand_unpaired_electron_target=snapshot["ligand_unpaired_electron_target"],
            ligand_phase_history=tuple(snapshot["ligand_phase_history"]),
            metal_phase_history=tuple(snapshot.get("metal_phase_history", ())),
            metal_states=tuple(
                _MetalAtomAssignment(*state) for state in snapshot.get("metal_states", ())
            ),
        )
        return cls(
            rank=rank,
            selection_round=selection_round,
            score=key[-2] if metal is not None else key[-1],
            selection_key=tuple(key),
            organic_selection_key=organic_key,
            graph_tie_break_key=tuple(snapshot["graph_tie_break_key"]),
            ligand_metrics=_CandidateLigandDetails(**ligand),
            metal_metrics=metal,
            trace=trace,
        )


class RankedCandidate(NamedTuple):
    """A finalized molecule and the selection record for its rank.

    Attributes
    ----------
    mol : Chem.Mol
        RDKit molecule after the requested coordination, aromaticity and stereo processing, in
        input XYZ atom order.
    details : CandidateScoreDetails
        Winning-round CandidateScoreDetails. Start with rank, selection_round and
        trace.metal_states. See help(type(details)) for key positions, filters, tie-breaks and a
        worked example.
    """

    mol: Chem.Mol
    details: CandidateScoreDetails
