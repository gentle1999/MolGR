#pragma once

#include "molgr/config.h"
#include "molgr/state.h"
#include "molgr/utils/no_metals/selection.h"

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace molgr::metal { class RankingSites; }

namespace molgr
{
    namespace metal
    {
        namespace scoring
        {
            /// Copy-only diagnostic used by ring-cumulene scoring and regression tests.
            /// @param mol Molecular graph supplying the coordinates, connectivity and atom labels.
            /// @param atom_index One-based Open Babel atom index.
            /// @return True if an aromatic alternative relieves the bent ring-allene assignment.
            bool HasAromaticRingAlleneResonance(const OpenBabel::OBMol &mol, int atom_index);

            /// Read the index of the metal-state combination that produced this candidate.
            /// @param candidate Candidate electronic assignment being evaluated.
            /// @return Original combination index, defaulting to zero when absent.
            int CandidateCombinationIndex(const molgr::state::MetalCandidateState &candidate);

            /// Read an integer candidate diagnostic, returning the fallback when the key is absent.
            /// @param candidate Candidate electronic assignment being evaluated.
            /// @param key Lookup key for the recorded state or property.
            /// @param fallback Value used when the requested information is unavailable.
            /// @return Stored numeric metadata value, or the supplied fallback.
            int MetadataInt(
                const molgr::state::MetalCandidateState &candidate,
                const std::string &key,
                int fallback = 0);

            /// Read a floating-point candidate diagnostic, returning the fallback when the key is absent.
            /// @param candidate Candidate electronic assignment being evaluated.
            /// @param key Lookup key for the recorded state or property.
            /// @param fallback Value used when the requested information is unavailable.
            /// @return Stored numeric metadata value, or the supplied fallback.
            double MetadataDouble(
                const molgr::state::MetalCandidateState &candidate,
                const std::string &key,
                double fallback = 0.0);

            /// One search layer. Intrinsic terms are evaluated only for candidates still
            /// tied at that priority, and survive removal of a different ligand.
            class LigandRanking
            {
                using Candidate = state::MetalCandidateState;
                struct Terms
                {
                    std::optional<std::pair<double, no_metals::selection::GeometryKey>> geometry;
                    std::optional<std::pair<int, int>> local_conflicts;
                    std::optional<organic_topology::OrganicTopologyMetrics> topology;
                    no_metals::selection::LigandRankTerms ligand;
                };
                struct Group
                {
                    std::vector<std::size_t> indices;
                    // Earliest original position among this rank and every later member.
                    std::vector<std::size_t> first_positions;
                    std::size_t initial_position = 0;
                    std::size_t next = 0;
                };

                std::vector<Candidate> candidates_;
                std::vector<Terms> terms_;
                organic_topology::RingPathCache ring_paths_;
                std::map<int, Group> groups_;
                std::vector<int> group_order_;
                config::MolGRConfig config_;

                const std::pair<double, no_metals::selection::GeometryKey> &Geometry(std::size_t i);
                const std::pair<int, int> &LocalConflicts(std::size_t i);
                const no_metals::selection::StructuralKey &Structure(std::size_t i);
                double Energy(std::size_t i);
                const no_metals::selection::NoMetalGraphTieBreakKey &Graph(std::size_t i);
                bool Less(std::size_t a, std::size_t b);
                const Candidate &Representative(std::size_t i);

            public:
                LigandRanking(std::vector<Candidate> candidates, const config::MolGRConfig &config);
                std::vector<Candidate> Representatives(bool rank_all = false);
                const Candidate *RemoveWinner(int group, bool prepare_metrics);
                std::size_t FirstPosition(const Candidate &representative) const;
                const no_metals::selection::LigandRankTerms &CurrentLigandTerms(int group) const;
            };

            /// Resolve ligand contributors before comparing different metal assignments.
            /// @param candidates Candidate assignments under comparison.
            /// @param config Settings for the current reconstruction or scoring operation.
            /// @return Ligand assignments retained after geometry, electronic-state and score comparison.
            std::vector<molgr::state::MetalCandidateState> SelectLigandAlternatives(
                std::vector<molgr::state::MetalCandidateState> candidates,
                const molgr::config::MolGRConfig &config);

            struct ChargeReference
            {
                int combination_index;
                double penalty;
                std::map<int, int> valences;
            };

            struct ChargeReferenceGroups
            {
                // Sorted first-round snapshots; smaller indices are preferred.
                std::vector<ChargeReference> references;
                std::map<std::pair<int, int>, std::size_t> by_occupation;
                std::map<std::tuple<int, int, int, int>, std::size_t> by_aromaticity;
                std::map<int, std::size_t> by_combination;
            };

            /// Rank metal–ligand assignments and return an empty optional when none can be selected.
            /// @param candidates Candidate assignments under comparison.
            /// @param config Settings for the current reconstruction or scoring operation.
            /// @param reference First-round snapshot shared across calls for one XYZ frame.
            /// @return Best scored metal-ligand candidate, or an empty optional when none is available.
            std::optional<molgr::state::MetalCandidateState> SelectBestCandidate(
                const std::vector<molgr::state::MetalCandidateState> &candidates,
                const molgr::config::MolGRConfig &config,
                ChargeReferenceGroups *reference = nullptr);

            /// Compare the clean representatives of this layer using its frozen references.
            /// Retains intrinsic charge comparisons and evaluates partner-dependent terms on copies.
            std::optional<state::MetalCandidateState> SelectNextRepresentative(
                std::vector<state::MetalCandidateState> &representatives,
                const config::MolGRConfig &config, const ChargeReferenceGroups &frozen_reference, RankingSites *site_cache = nullptr);

            /// Update pool-dependent metal and ligand scores before selecting the best admissible assignment.
            /// @param candidates Candidate assignments under comparison.
            /// @param config Settings for the current reconstruction or scoring operation.
            /// @param reference First-round snapshot shared across calls for one XYZ frame.
            /// @return Best scored metal-ligand candidate, or an empty optional when none is available.
            std::optional<molgr::state::MetalCandidateState> SelectBestCandidateInPlace(
                std::vector<molgr::state::MetalCandidateState> *candidates,
                const molgr::config::MolGRConfig &config,
                ChargeReferenceGroups *reference = nullptr, RankingSites *site_cache = nullptr);

            /// Attach the shared no-metal reconstruction and count discordance features.
            /// @param candidate Candidate electronic assignment being evaluated.
            /// @param no_metal_state Ligand graph and electronic budgets at this stage of reconstruction.
            /// @param config Settings for the current reconstruction or scoring operation.
            /// @return Metal candidate carrying the supplied ligand state and its derived scoring data.
            molgr::state::MetalCandidateState PrepareCandidateWithNoMetalState(
                const molgr::state::MetalCandidateState &candidate,
                const std::shared_ptr<molgr::state::ReconstructionState> &no_metal_state,
                const molgr::config::MolGRConfig &config);

        }
    }
}
