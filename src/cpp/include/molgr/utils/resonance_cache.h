#pragma once

#include <cstddef>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace molgr::resonance
{
    /// One serial search over targets of the same indexed ligand and geometry.
    /// Configuration is fixed except for the traversal limits. No molecule,
    /// per-target queue, validation decision or candidate history is shared.
    struct TargetSearchCache
    {
        struct Move
        {
            std::tuple<int, int, int> atoms;
            bool unresolved;
        };
        struct Cleanup
        {
            bool changed;
            std::string labels;
        };
        // Bound retained entries during unusually large searches. A full cache
        // still serves existing entries and computes other states normally.
        static constexpr std::size_t capacity = 4096;
        std::unordered_map<std::string, std::vector<Move>> moves;
        std::unordered_map<std::string, Cleanup> cleanups;
    };
}
