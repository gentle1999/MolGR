"""Dataset-independent native graph comparison and explicit source policies."""

from __future__ import annotations

import hashlib
import math


DEFAULT_POLICY = {
    "use_chirality": False,
    "ignore_metal_coordination_bonds": True,
    "max_resonance": 5000,
    "comparison_timeout_seconds": 5.0,
}


def comparison_policy(source, timeout=None):
    """Copy the source policy and apply an optional wall-time limit for this run."""
    if (
        source.get("dataset") == "borylxat"
        and source.get("release", {}).get("geometry_basis") != "GS_OPT"
    ):
        raise ValueError(
            "Reprepare BorylXAT with optimized component coordinates and mapped reaction references"
        )
    policy = dict(source["comparison_policy"])
    if set(policy) != set(DEFAULT_POLICY):
        raise ValueError("Invalid comparison policy fields; prepare the case store again")
    for key in ("use_chirality", "ignore_metal_coordination_bonds"):
        if type(policy[key]) is not bool:
            raise ValueError(f"Invalid comparison policy: {key}")
    budget = policy["max_resonance"]
    if type(budget) is not int or budget < 1:
        raise ValueError("Invalid comparison policy: max_resonance")
    source_timeout = _checked_timeout(policy["comparison_timeout_seconds"])
    if timeout is not None:
        timeout = _checked_timeout(timeout)
        if source.get("comparison_policy_locked") and timeout > source_timeout:
            raise ValueError("Comparison timeout exceeds the publisher's limit")
        policy["comparison_timeout_seconds"] = timeout
    return policy


def molgr_output_options(policy):
    """Generate the stereochemistry and coordination features used for scoring."""
    return {
        "make_stereochemistry": policy["use_chirality"],
        "make_dative_bonds": not policy["ignore_metal_coordination_bonds"],
    }


def _checked_timeout(value):
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
        or value <= 0
    ):
        raise ValueError("Invalid comparison policy: comparison_timeout_seconds")
    return value


def native_reference(data, digest):
    """Load the stored native graph without a lossy SMILES round trip."""
    from rdkit import Chem

    if data is None or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Native reference hash mismatch")
    mol = Chem.Mol(data)
    if mol is None:
        raise ValueError("Invalid native reference graph")
    return mol


def compare_output(
    reference,
    output,
    *,
    max_resonance=5000,
    use_chirality=False,
    ignore_metal_coordination_bonds=True,
    use_mapped_donor_pairs=False,
):
    """Compare the returned graph, independently of API status or display SMILES.

    Each source supplies one reference. Set use_mapped_donor_pairs=True for the
    experimental stereo-free donor-pair proof. The default reproduces frozen scores.
    """
    from molgr.utils.equivalence import evaluate_equivalence

    if use_mapped_donor_pairs and (use_chirality or not ignore_metal_coordination_bonds):
        raise ValueError("Mapped donor pairs require stereo-free, coordination-ignoring scoring")
    if reference["reference_status"] != "valid" or output is None or output.rdkit_mol is None:
        return {}
    try:
        if use_mapped_donor_pairs:
            from benchmarks.dataset_xyz_benchmark.donor_pair import compare_with_donor_pairs

            trial = compare_with_donor_pairs(
                reference["ground_truth_rdmol"], output.rdkit_mol, max_resonance=max_resonance
            )
            return {
                "decision": trial.decision.value,
                "comparison_reason": trial.reason,
                "original_decision": trial.original.decision.value,
                "donor_mapping": trial.donor_mapping,
            }
        info = evaluate_equivalence(
            reference["ground_truth_rdmol"],
            output.rdkit_mol,
            use_chirality=use_chirality,
            max_resonance=max_resonance,
            ignore_metal_coordination_bonds=ignore_metal_coordination_bonds,
        )
        decision, reason = info.decision.value, info.reason
    except Exception as exc:
        decision, reason = "inconclusive", repr(exc)
    return {"decision": decision, "comparison_reason": reason}
