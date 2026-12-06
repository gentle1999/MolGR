#pragma once

#include "molgr/config.h"
#include "molgr/state.h"
#include "molgr/diagnostics.h"
#include "molgr/utils/utils.h"
#include "molgr/utils/no_metals/selection.h"

#include <functional>
#include <memory>
#include <string>

namespace molgr
{
    namespace pipeline
    {
        namespace reconstruct_with_metals
        {
            // Visit one raw rank; false stops before selecting the next winner.
            using VisitRank = std::function<bool(
                const OpenBabel::OBMol &graph,
                state::ReconstructionState &ligand,
                const state::MetalCandidateState *winner,
                const state::MetalCandidateState *ligand_representative)>;

            using VisitRankWithTerms = std::function<bool(
                const OpenBabel::OBMol &graph,
                molgr::state::ReconstructionState &ligand,
                const molgr::state::MetalCandidateState *winner,
                const molgr::state::MetalCandidateState *ligand_representative,
                const no_metals::selection::LigandRankTerms *ligand_terms)>;

            // Owns the remaining rank state. One call emits at most one graph.
            using NextRank = std::function<bool(const VisitRankWithTerms &)>;

            /// Reconstruct a graph at the requested net charge and unpaired-electron count. Optional outputs
            /// retain failure diagnostics and metal candidates.
            /// @param xyz_block XYZ text containing the declared atom count and Cartesian coordinates in
            ///     angstroms.
            /// @param total_charge Target net formal charge of the full input.
            /// @param total_radical_electrons Target number of unpaired electrons.
            /// @param config Settings for the current reconstruction or scoring operation.
            /// @param diagnostics Diagnostic record for the current reconstruction.
            /// @param candidate_pool Optional output for the metal candidates considered during selection.
            /// @param visit_rank Optional visitor for ordered graphs and their selection context.
            /// @return Reconstructed molecular records, or null if the targets cannot be satisfied.
            std::unique_ptr<molgr::utils::MoleculeData> Xyz2OmolMolData(
                const std::string &xyz_block,
                int total_charge,
                int total_radical_electrons,
                const molgr::config::MolGRConfig &config = molgr::config::GetDefaultConfig(),
                molgr::diagnostics::ReconstructionDiagnostics *diagnostics = nullptr,
                std::vector<molgr::state::MetalCandidateState> *candidate_pool = nullptr,
                const VisitRank &visit_rank = {});

            /// Ranked-output path. Graph-only visitors can omit diagnostics for uncontested ranks.
            /// With a cursor, the function returns nullptr and sets *cursor on success.
            /// The caller supplies a visitor on each pull. An empty cursor indicates failure.
            /// Destroy the cursor to discard pending ranks.
            std::unique_ptr<utils::MoleculeData> Xyz2OmolMolData(
                const std::string &xyz_block, int total_charge, int total_radical_electrons,
                const config::MolGRConfig &config, diagnostics::ReconstructionDiagnostics *diagnostics,
                std::vector<state::MetalCandidateState> *candidate_pool,
                const VisitRankWithTerms &visit_rank, bool rank_diagnostics, NextRank *cursor = nullptr);
        }
    }
}
