#pragma once

#include "molgr/state.h"

#include <any>
#include <unordered_map>

namespace molgr::metal
{
    // A LigandRanking owns a separate ligand snapshot for each metal assignment.
    // Reuse intrinsic site descriptions across copies of its representatives.
    // Pool comparisons and their conflict counts must be evaluated each round.
    class RankingSites
    {
        std::unordered_map<const void *, std::any> by_extractor_;

    public:
        template<auto Extract>
        static auto Describe(RankingSites *cache, const state::MetalCandidateState &candidate)
        {
            using Result = decltype(Extract(candidate));
            if (!cache || !candidate.no_metal_state)
                return Extract(candidate);

            // Each template instantiation identifies one extractor and result type.
            static char identity;
            using Descriptions = std::unordered_map<const state::ReconstructionState *, Result>;
            auto &storage = cache->by_extractor_[&identity];
            if (!storage.has_value())
                storage.emplace<Descriptions>();
            auto &entries = std::any_cast<Descriptions &>(storage);
            const auto *ligand = candidate.no_metal_state.get();
            auto found = entries.find(ligand);
            if (found == entries.end())
                found = entries.emplace(ligand, Extract(candidate)).first;
            return found->second;
        }
    };
}
