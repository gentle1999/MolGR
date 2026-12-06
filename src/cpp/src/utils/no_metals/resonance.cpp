#include "molgr/utils/no_metals/resonance.h"

#include "molgr/pipeline/resonance.h"
#include "molgr/stages/clean.h"
#include "molgr/stages/eliminate.h"
#include "molgr/stages/fresh.h"
#include "molgr/stages/preprocess.h"
#include "molgr/utils/conversions.h"
#include "molgr/utils/consts.h"
#include "molgr/utils/electrons.h"
#include "molgr/utils/no_metals/selection.h"
#include "molgr/utils/resonance.h"
#include "molgr/compat/openbabel_iter.h"
#include "molgr/vendor/openbabel_copy.h"
#include "molgr/vendor/openbabel_threading.h"

#include <openbabel/bond.h>

#include <algorithm>
#include <chrono>
#include <cstring>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
    using molgr::vendor::openbabel_threading::RingPaths;
    using RawStateKey = molgr::no_metals::resonance::RawStateKey;
    using ProcessedStateKey = molgr::no_metals::resonance::ProcessedStateKey;

    /// A ligand graph before validation, with indices back to its seed and traversal order.
    struct RawResonanceCandidate
    {
        std::size_t seed_index = 0;
        std::size_t resonance_index = 0;
        std::size_t raw_index = 0;
        std::shared_ptr<OpenBabel::OBMol> omol;
    };

    /// Register each seed once, keeping the first occurrence and its diagnostics.
    void AppendUniqueSeed(std::vector<molgr::state::ReconstructionState> &pool,
                          std::set<RawStateKey> &seen,
                          molgr::state::ReconstructionState &&state)
    {
        if (seen.emplace(molgr::resonance::BuildResonanceStateKey(state.Mol()),
                         state.given_charge).second)
        {
            pool.push_back(std::move(state));
        }
    }

    /// Sum explicitly assigned unpaired electrons across the molecular graph.
    /// @param mol Ligand graph supplying the atom labels, coordinates and bond orders.
    /// @return Number of real unpaired electrons, excluding deferred pairs.
    int RealUnpairedElectrons(const OpenBabel::OBMol &mol)
    {
        int count = 0;
        auto &mutable_mol = const_cast<OpenBabel::OBMol &>(mol);
        FOR_ATOMS_OF_MOL(atom_iter, mutable_mol)
        {
            count += molgr::utils::GetUnpairedElectronCount(*atom_iter);
        }
        return count;
    }

    /// Find boron-neighbor bonds eligible for radical-generating bond reduction.
    /// @param mol Ligand graph supplying the atom labels, coordinates and bond orders.
    /// @return Pairs of boron and neighboring atom indices eligible for reduction.
    std::vector<std::pair<int, int>> BoronNeighborRadicalBonds(const OpenBabel::OBMol &mol)
    {
        std::vector<std::pair<int, int>> pairs;
        auto &mutable_mol = const_cast<OpenBabel::OBMol &>(mol);
        FOR_BONDS_OF_MOL(bond_iter, mutable_mol)
        {
            if (bond_iter->GetBondOrder() != 2 || bond_iter->IsAromatic())
            {
                continue;
            }
            auto *boron = bond_iter->GetBeginAtom();
            auto *neighbor = bond_iter->GetEndAtom();
            if (boron->GetAtomicNum() != 5 || boron->GetFormalCharge() != -1)
            {
                std::swap(boron, neighbor);
            }
            if (boron->GetAtomicNum() != 5 || molgr::kNonMetalDict.count(neighbor->GetAtomicNum()) == 0 ||
                boron->GetFormalCharge() != -1 || neighbor->GetFormalCharge() != 0 ||
                boron->GetTotalValence() != 4)
            {
                continue;
            }
            /// Require zero unpaired electrons and no deferred two-electron marker on the proposed boron
            /// partner.
            const auto closed_shell = [](OpenBabel::OBAtom &atom)
            {
                return molgr::utils::GetUnpairedElectronCount(atom) == 0 &&
                       molgr::utils::GetLonePairCount(atom) == 0 &&
                       !molgr::utils::HasUnresolvedTwoElectronCenter(atom);
            };
            if (closed_shell(*boron) && closed_shell(*neighbor))
            {
                pairs.emplace_back(boron->GetIdx(), neighbor->GetIdx());
            }
        }
        std::sort(pairs.begin(), pairs.end());
        return pairs;
    }

    /// Turn B-=X into B- radical-X+ using one positive-charge/radical unit.
    /// @param mol Ligand graph supplying the atom labels, coordinates and bond orders.
    /// @param charge Signed formal charge used for this electronic assignment.
    /// @param target_radicals Target number of unpaired electrons.
    /// @param boron_idx One-based atom index in the ligand graph.
    /// @param neighbor_idx One-based atom index in the ligand graph.
    /// @return True when the requested edit was applied to the graph.
    bool ReduceBoronNeighborBond(
        OpenBabel::OBMol &mol, int &charge, int target_radicals,
        int boron_idx, int neighbor_idx)
    {
        if (charge <= 0 || RealUnpairedElectrons(mol) >= target_radicals)
        {
            return false;
        }
        const auto pairs = BoronNeighborRadicalBonds(mol);
        if (std::find(pairs.begin(), pairs.end(), std::make_pair(boron_idx, neighbor_idx)) == pairs.end())
        {
            return false;
        }
        auto *boron = mol.GetAtom(boron_idx);
        auto *neighbor = mol.GetAtom(neighbor_idx);
        auto *bond = mol.GetBond(boron, neighbor);
        /// Restore the original boron bond and endpoint labels when the proposed reduction fails
        /// validation.
        const auto restore = [&]()
        {
            bond->SetBondOrder(2);
            boron->SetFormalCharge(-1);
            neighbor->SetFormalCharge(0);
            for (auto *atom : {boron, neighbor})
            {
                molgr::utils::SetUnpairedElectronCount(*atom, 0);
                molgr::utils::SetLonePairCount(*atom, 0);
                molgr::utils::SetUnresolvedTwoElectronCenter(*atom, false);
            }
        };
        // Do not interpret absent labels as a valid closed-shell starting state.
        if (molgr::reconstruct::AssignChargeRadicalForAtom(*neighbor))
        {
            restore();
            return false;
        }
        bond->SetBondOrder(1);
        neighbor->SetFormalCharge(1);
        molgr::reconstruct::AssignChargeRadicalForAtom(*boron);
        molgr::reconstruct::AssignChargeRadicalForAtom(*neighbor);
        /// Check the rebuilt endpoint's formal charge, unpaired count and resolved electron classification.
        const auto matches = [](OpenBabel::OBAtom &atom, int expected_charge, int radicals)
        {
            return atom.GetFormalCharge() == expected_charge &&
                   molgr::utils::GetUnpairedElectronCount(atom) == radicals &&
                   molgr::utils::GetLonePairCount(atom) == 0 &&
                   !molgr::utils::HasUnresolvedTwoElectronCenter(atom);
        };
        // Exactly one new B radical and one positive charge; reject extra deficits.
        if (!matches(*boron, -1, 1) || !matches(*neighbor, 1, 0))
        {
            restore();
            return false;
        }
        --charge;
        return true;
    }

    /// Enumerate B=X reductions, including combinations, within the charge and radical budgets.
    void ExpandBoronNeighborRadicalSeeds(
        std::vector<molgr::state::ReconstructionState> &pool, std::set<RawStateKey> &seen)
    {
        constexpr std::size_t max_seeds = 256;
        if (std::none_of(pool.begin(), pool.end(), [](const auto &state)
                         { return state.given_charge > 0 && state.total_radical_electrons > 0; }))
        {
            return;
        }
        std::size_t next_index = 0;
        while (next_index < pool.size() && pool.size() < max_seeds)
        {
            // Copy the state: appending candidates can invalidate vector references.
            const auto state = pool[next_index++];
            if (state.given_charge <= 0 || state.total_radical_electrons <= 0 ||
                RealUnpairedElectrons(state.Mol()) >= state.total_radical_electrons)
            {
                continue;
            }
            for (const auto &[boron_idx, neighbor_idx] : BoronNeighborRadicalBonds(state.Mol()))
            {
                auto machine = molgr::state::OmolStateMachine::FromReconstructionState(state);
                machine = machine.Branch(
                    "branch_boron_neighbor_radical_seed",
                    molgr::utils::CloneMolTopologyShared(state.Mol()));
                if (!machine.RunOmolChargeStage(
                        "reduce_boron_neighbor_bond_for_radical", ReduceBoronNeighborBond,
                        state.total_radical_electrons, boron_idx, neighbor_idx))
                {
                    continue;
                }
                AppendUniqueSeed(pool, seen, machine.FreezeLike(state));
                if (pool.size() >= max_seeds)
                {
                    break;
                }
            }
        }
    }

    /// Try the carbene move once on each seed present after boron expansion.
    void AppendCarbeneVariants(
        std::vector<molgr::state::ReconstructionState> &pool, std::set<RawStateKey> &seen)
    {
        const auto seed_count = pool.size();
        for (std::size_t index = 0; index < seed_count; ++index)
        {
            const auto &state = pool[index];
            // This move consumes an unresolved two-electron center at its source.
            // A seed without one cannot produce a variant and needs no graph copy.
            bool has_center = false;
            const auto &mol = state.Mol();
            for (unsigned int i = 1; i <= mol.NumAtoms(); ++i)
            {
                if (molgr::utils::HasUnresolvedTwoElectronCenter(*mol.GetAtom(i)))
                {
                    has_center = true;
                    break;
                }
            }
            if (!has_center) continue;
            auto machine = molgr::state::OmolStateMachine::FromReconstructionState(state);
            auto next_mol = molgr::utils::CloneMolTopologyShared(state.Mol());
            machine = machine.Branch(std::nullopt, std::move(next_mol));
            if (machine.RunOmolStage("relocate_carbene_radical_for_resonance",
                                     molgr::reconstruct::CleanCarbeneNeighborUnsaturated))
            {
                AppendUniqueSeed(pool, seen, machine.FreezeLike(state));
            }
        }
    }

    /// Retain a traversal label only if an existing path to this state does not dominate it.
    /// @param labels_by_state Nondominated traversal labels already associated with each state.
    /// @param state_key Fingerprint of the current resonance state.
    /// @param label Proposed traversal cost label for this graph.
    /// @return True if the new label survives dominance pruning.
    bool RegisterTraversalLabel(
        std::map<RawStateKey, std::vector<std::pair<int, int>>> &labels_by_state,
        const RawStateKey &state_key,
        const std::pair<int, int> &label)
    {
        auto &labels = labels_by_state[state_key];
        for (const auto &known : labels)
        {
            if (known.first <= label.first && known.second <= label.second)
            {
                return false;
            }
        }
        labels.erase(
            std::remove_if(
                labels.begin(),
                labels.end(),
                [&label](const auto &known)
                {
                    return label.first <= known.first && label.second <= known.second;
                }),
            labels.end());
        labels.push_back(label);
        return true;
    }

    using SearchCache = molgr::resonance::TargetSearchCache;

    // The cache is restricted to one indexed XYZ. Recovery can change the
    // connectivity, so include the endpoints and ring flags of every bond.
    std::string CleanupKey(OpenBabel::OBMol &mol)
    {
        std::string key;
        key.resize((1 + mol.NumAtoms() * 6 + mol.NumBonds() * 4) * sizeof(int));
        auto *p = key.data();
        auto put = [&](int x) { std::memcpy(p, &x, sizeof(x)); p += sizeof(x); };
        put(mol.NumAtoms());
        FOR_ATOMS_OF_MOL(a, mol)
        {
            put(a->GetFormalCharge());
            put(a->GetImplicitHCount());
            put(molgr::utils::GetUnpairedElectronCount(*a));
            put(molgr::utils::GetLonePairCount(*a));
            put(molgr::utils::HasUnresolvedTwoElectronCenter(*a));
            put(a->IsAromatic());
        }
        FOR_BONDS_OF_MOL(b, mol)
        {
            put(b->GetBeginAtomIdx());
            put(b->GetEndAtomIdx());
            put(b->GetBondOrder());
            put(b->GetFlags());
        }
        return key;
    }

    // Cleanup changes electron labels and bond orders in place. Even a
    // negative result refreshes aromatic flags. Keep the caller's molecule,
    // ring objects, charge budget and phase history.
    std::string CleanupLabels(OpenBabel::OBMol &mol, bool changed)
    {
        std::string labels;
        labels.reserve(mol.NumAtoms() * (changed ? 1 + 4 * sizeof(int) : 1) +
                       mol.NumBonds() * (changed ? 1 + sizeof(int) : 1));
        auto put = [&](int x) { labels.append(reinterpret_cast<const char *>(&x), sizeof(x)); };
        FOR_ATOMS_OF_MOL(a, mol)
        {
            labels.push_back(a->IsAromatic());
            if (!changed) continue;
            put(a->GetFormalCharge());
            put(molgr::utils::GetUnpairedElectronCount(*a));
            put(molgr::utils::GetLonePairCount(*a));
            put(molgr::utils::HasUnresolvedTwoElectronCenter(*a));
        }
        FOR_BONDS_OF_MOL(b, mol)
        {
            labels.push_back(b->IsAromatic());
            if (changed) put(b->GetBondOrder());
        }
        return labels;
    }

    bool RestoreCleanup(OpenBabel::OBMol &mol, const SearchCache::Cleanup &entry)
    {
        auto *p = entry.labels.data();
        auto read = [&] { int x; std::memcpy(&x, p, sizeof(x)); p += sizeof(x); return x; };
        FOR_ATOMS_OF_MOL(a, mol)
        {
            a->SetAromatic(*p++);
            if (!entry.changed) continue;
            a->SetFormalCharge(read());
            int radicals = read(), pairs = read(), unresolved = read();
            if (radicals != molgr::utils::GetUnpairedElectronCount(*a))
                molgr::utils::SetUnpairedElectronCount(*a, radicals);
            if (pairs != molgr::utils::GetLonePairCount(*a))
                molgr::utils::SetLonePairCount(*a, pairs);
            if (unresolved != molgr::utils::HasUnresolvedTwoElectronCenter(*a))
                molgr::utils::SetUnresolvedTwoElectronCenter(*a, unresolved);
        }
        FOR_BONDS_OF_MOL(b, mol)
        {
            b->SetAromatic(*p++);
            if (entry.changed) b->SetBondOrder(read());
        }
        return entry.changed;
    }

    bool CleanWithSharedRingPaths(OpenBabel::OBMol &mol, RingPaths &paths, SearchCache *cache)
    {
        molgr::vendor::openbabel_threading::PrepareSharedRingPaths(mol, paths);
        if (!cache || !mol.HasSSSRPerceived() || mol.HasHybridizationPerceived())
            return molgr::reconstruct::CleanResonances(mol);
        molgr::vendor::openbabel_threading::PrepareForSmartsMatching(mol);
        std::string key = CleanupKey(mol);
        const auto found = cache->cleanups.find(key);
        if (found != cache->cleanups.end())
            return RestoreCleanup(mol, found->second);
        const bool changed = molgr::reconstruct::CleanResonances(mol);
        if (cache->cleanups.size() < SearchCache::capacity &&
            mol.HasAromaticPerceived() && !mol.HasHybridizationPerceived())
            cache->cleanups.emplace(std::move(key), SearchCache::Cleanup{changed, CleanupLabels(mol, changed)});
        return changed;
    }

    /// Normalize, deduplicate and validate a raw resonance graph against the ligand seed's targets.
    /// @param raw Resonance graph before charge cleanup and validation.
    /// @param seed Initial ligand state for this search.
    /// @param seen_processed_states Fingerprints of already normalized ligand graphs.
    /// @param config Settings for the current reconstruction or scoring operation.
    /// @param metal_distances Nearest eligible metal-contact distances indexed by ligand atom, in
    ///     milliangstroms.
    /// @param paths Shared ring paths for successive graphs descended from this seed.
    /// @return Prepared, distinct candidate states ready for evaluation.
    std::vector<molgr::state::ReconstructionState> PrepareCandidate(
        RawResonanceCandidate &raw,
        const molgr::state::ReconstructionState &seed,
        std::set<ProcessedStateKey> &seen_processed_states,
        const molgr::config::MolGRConfig &config,
        const std::vector<int> &metal_distances, RingPaths &paths, molgr::resonance::TargetSearchCache *cache)
    {
        auto machine = molgr::state::OmolStateMachine::FromReconstructionState(seed);
        machine = machine.Branch(
            "branch_resonance_candidate",
            std::move(raw.omol));
        const int target_radical_electrons = machine.total_radical_electrons;
        machine.RunOmolChargeStage(
            "process_resonance_eliminate_1_3_dipole_postive",
            molgr::reconstruct::Eliminate13DipolePostive);
        machine.RunOmolChargeStage(
            "process_resonance_eliminate_possible_cp_like_radical_anion",
            molgr::reconstruct::EliminatePossibleCPLikeRadicalAnion,
            machine.total_radical_electrons, metal_distances);
        machine.RunOmolStage(
            "process_resonance_clean_possible_1_3_dipole",
            molgr::reconstruct::CleanPossible13Dipole,
            machine.given_charge,
            machine.total_radical_electrons);
        // Only a failed precheck excludes both subsequent pair rules. A
        // successful precheck with no 1,4 path still permits other paths.
        bool eligible;
        const auto skipAdjacent = +[](OpenBabel::OBMol &, int, int) { return false; };
        const auto skip16 = +[](OpenBabel::OBMol &mol, int, int) {
            molgr::vendor::openbabel_threading::PrepareForSmartsMatching(mol);
            return false;
        };
        machine.RunOmolStage(
            "process_resonance_clean_1_4_radicals",
            molgr::reconstruct::Clean14RadicalsWithEligibility,
            machine.given_charge,
            machine.total_radical_electrons, eligible);
        machine.RunOmolStage(
            "process_resonance_clean_neighbor_radicals",
            eligible ? molgr::reconstruct::CleanNeighborRadicals : skipAdjacent,
            machine.given_charge,
            machine.total_radical_electrons);
        machine.RunOmolStage(
            "process_resonance_clean_1_6_radicals",
            eligible ? molgr::reconstruct::Clean16Radicals : skip16,
            machine.given_charge,
            machine.total_radical_electrons);
        machine.RunOmolChargeStage(
            "process_resonance_eliminate_positive_charges_1",
            molgr::reconstruct::EliminatePositiveChargesWithTarget, target_radical_electrons);
        const bool negative_hit = machine.RunOmolChargeStage(
            "process_resonance_eliminate_negative_charges",
            molgr::reconstruct::EliminateNegativeCharges, target_radical_electrons, metal_distances);
        // The first positive pass runs to exhaustion. Keep the no-op phase in
        // diagnostics when the intervening negative pass leaves that state intact.
        const char *second_positive = "process_resonance_eliminate_positive_charges_2";
        if (negative_hit)
            machine.RunOmolChargeStage(second_positive, molgr::reconstruct::EliminatePositiveChargesWithTarget,
                                       target_radical_electrons);
        else
            machine.Annotate(second_positive);
        machine.RunOmolStage(
            "process_resonance_clean_resonances",
            CleanWithSharedRingPaths, paths, cache);
        machine.Annotate("full_resonance_normalization");

        std::vector<molgr::state::ReconstructionState> candidates;
        auto &validated_mol = machine.EnsureUniqueMol();
        ProcessedStateKey processed_key{
            molgr::resonance::BuildResonanceStateKey(validated_mol),
            machine.given_charge,
        };
        const auto [normalized, inserted] = seen_processed_states.insert(std::move(processed_key));
        if (!inserted)
        {
            return candidates;
        }
        if (!molgr::reconstruct::ValidateOmol(
                validated_mol,
                seed.total_charge,
                seed.total_radical_electrons))
        {
            return candidates;
        }
        // Validation resolves the markers in place. The normalized key retains their
        // original positions, including a center consumed by an open-shell anion.
        const auto &atoms_before_validation = normalized->first.atom_keys;
        int unresolved_count = 0;
        int triplet_center_count = 0;
        for (std::size_t i = 0; i < atoms_before_validation.size(); ++i)
        {
            if (std::get<4>(atoms_before_validation[i]))
            {
                ++unresolved_count;
                if (molgr::utils::GetUnpairedElectronCount(*validated_mol.GetAtom(i + 1)) == 2)
                {
                    ++triplet_center_count;
                }
            }
        }
        if (unresolved_count > 0)
        {
            machine.Annotate("resolve_unresolved_two_electron_centers_at_validation");
            machine.metadata["unresolved_two_electron_singlet_centers"] =
                unresolved_count - triplet_center_count;
            machine.metadata["unresolved_two_electron_triplet_centers"] =
                triplet_center_count;
        }
        machine.Annotate("validate_no_metal_candidate");
        machine.metadata["resonance_seed_index"] =
            static_cast<int>(raw.seed_index);
        machine.metadata["resonance_index"] =
            static_cast<int>(raw.resonance_index);
        machine.metadata["resonance_raw_index"] =
            static_cast<int>(raw.raw_index);
        machine.metadata["resonance_normalization"] = "full_resonance_normalization";
        auto candidate = machine.FreezeLike(seed);
        try
        {
            molgr::no_metals::selection::ScoreReconstructionCandidate(candidate, config);
        }
        catch (const std::exception &)
        {
            return candidates;
        }
        candidates.push_back(std::move(candidate));
        return candidates;
    }
}

namespace molgr
{
    namespace no_metals
    {
        namespace resonance
        {
            std::vector<molgr::state::ReconstructionState> BuildResonanceSeedPool(
                std::vector<molgr::state::ReconstructionState> neighbor_seeds)
            {
                std::set<RawStateKey> seen;
                std::vector<molgr::state::ReconstructionState> pool;
                pool.reserve(neighbor_seeds.size());
                for (auto &seed : neighbor_seeds)
                {
                    AppendUniqueSeed(pool, seen, std::move(seed));
                }
                ExpandBoronNeighborRadicalSeeds(pool, seen);
                AppendCarbeneVariants(pool, seen);
                return pool;
            }

    // Electron bookkeeping: radical traversal moves only real unpaired electrons.
    // Active lone pairs and unresolved markers stay in state keys. Validation is
    // the sole step that resolves deferred centers against the global spin budget.
    std::vector<molgr::state::ReconstructionState> SearchResonanceCandidates(
                const std::vector<molgr::state::ReconstructionState> &states,
                const molgr::config::MolGRConfig &config,
                molgr::pipeline::perf::RunTimingReducer *timing_reducer,
                ResonanceSearchSession *session,
                const std::vector<int> &metal_distances, std::set<RawStateKey> *budget_raw_keys,
                molgr::resonance::TargetSearchCache *cache)
            {
                ResonanceSearchSession local_session;
                auto &search_session = session == nullptr ? local_session : *session;
                std::vector<RawResonanceCandidate> raw_candidates;
                const int resonance_max_depth = std::max(0, config.resonance.max_depth);
                const int max_discrepancy = std::max(
                    0,
                    config.resonance.limited_discrepancy_max_discrepancy);

                const auto walk_started = std::chrono::steady_clock::now();
                std::size_t pruned_expansion_count = 0;
                for (std::size_t seed_index = 0; seed_index < states.size(); ++seed_index)
                {
                    std::size_t resonance_index = 0;
                    const auto &state = states[seed_index];
                    reconstruct::WalkRadicalResonancesLimitedDiscrepancy(
                        state.Mol(),
                        resonance_max_depth,
                        [&](const reconstruct::ResonanceSearchNode &node) -> bool
                        {
                            RawStateKey raw_key{node.state_key, state.given_charge};
                            bool should_expand = true;
                            if (node.depth < resonance_max_depth)
                            {
                                should_expand = RegisterTraversalLabel(
                                    search_session.labels_by_state,
                                    raw_key,
                                    {node.depth, node.discrepancy});
                                if (!should_expand)
                                {
                                    ++pruned_expansion_count;
                                }
                            }
                            if (search_session.seen_raw_states.insert(raw_key).second)
                            {
                                const auto evaluation_index = search_session.next_raw_index++;
                                if (budget_raw_keys && !budget_raw_keys->insert(raw_key).second) {
                                    ++resonance_index;
                                    return should_expand;
                                }
                                raw_candidates.push_back(
                                    RawResonanceCandidate{
                                        seed_index,
                                        resonance_index,
                                        evaluation_index,
                                        node.omol_owner,
                                    });
                            }
                            ++resonance_index;
                            return should_expand;
                        },
                        reconstruct::LimitedDiscrepancyTraversalConfig{max_discrepancy},
                        config, cache);
                }
                if (timing_reducer != nullptr)
                {
                    const auto now = std::chrono::steady_clock::now();
                    timing_reducer->AddResonanceWalkMs(
                        std::chrono::duration<double, std::milli>(now - walk_started).count());
                    timing_reducer->AddResonanceRawCandidates(
                        static_cast<double>(raw_candidates.size()));
                    timing_reducer->AddResonancePrunedExpansions(
                        static_cast<double>(pruned_expansion_count));
                }

                std::vector<molgr::state::ReconstructionState> candidates;
                const auto prepare_started = std::chrono::steady_clock::now();
                // Traversal and normalization change electron labels and bond orders.
                // Each contiguous run from one seed shares its indexed connectivity.
                RingPaths paths;
                std::size_t current_seed = 0;
                for (auto &raw : raw_candidates)
                {
                    if (current_seed != raw.seed_index)
                    {
                        paths.reset();
                        current_seed = raw.seed_index;
                    }
                    const auto &seed = states[raw.seed_index];
                    auto prepared_candidates = PrepareCandidate(
                        raw,
                        seed,
                        search_session.seen_processed_states,
                        config, metal_distances, paths, cache);
                    for (auto &candidate : prepared_candidates)
                    {
                        candidates.push_back(std::move(candidate));
                    }
                }
                if (timing_reducer != nullptr)
                {
                    const auto now = std::chrono::steady_clock::now();
                    timing_reducer->AddResonancePrepareMs(
                        std::chrono::duration<double, std::milli>(now - prepare_started).count());
                    timing_reducer->AddResonancePreparedCandidates(
                        static_cast<double>(raw_candidates.size()));
                    timing_reducer->AddResonanceValidCandidates(
                        static_cast<double>(candidates.size()));
                    timing_reducer->AddResonanceDedupCandidates(
                        static_cast<double>(candidates.size()));
                }
                return candidates;
            }
        }
    }
}
