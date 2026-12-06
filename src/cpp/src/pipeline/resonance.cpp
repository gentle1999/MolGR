#include "molgr/pipeline/resonance.h"

#include "molgr/utils/conversions.h"
#include "molgr/vendor/openbabel_copy.h"
#include "molgr/vendor/openbabel_threading.h"

#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <tuple>
#include <utility>

namespace
{
    template <typename... Fields>
    constexpr std::size_t PackedSize(const std::tuple<Fields...> &)
    {
        return (sizeof(Fields) + ...);
    }

    // Serialize the existing incremental state key without padding or a second
    // electronic-label scan. The current bond flags cover lazy perception after
    // an incremental move. Traversal clones share atom order and explicit H.
    std::string MoveCacheKey(const molgr::resonance::ResonanceStateKey &state, OpenBabel::OBMol &mol)
    {
        constexpr auto atom_size = PackedSize(molgr::resonance::ResonanceAtomKey{});
        constexpr auto bond_size = PackedSize(molgr::resonance::ResonanceBondKey{}) + sizeof(int);
        std::string key(sizeof(std::size_t) + state.atom_keys.size() * atom_size +
                        state.bond_keys.size() * bond_size, '\0');
        auto *p = key.data();
        auto put = [&](auto x) { std::memcpy(p, &x, sizeof(x)); p += sizeof(x); };
        auto fields = [&](auto... x) { (put(x), ...); };
        put(state.atom_keys.size());
        for (const auto &atom : state.atom_keys) std::apply(fields, atom);
        int i = 0;
        for (const auto &bond : state.bond_keys)
        {
            std::apply(fields, bond);
            put(static_cast<int>(mol.GetBond(i++)->GetFlags()));
        }
        return key;
    }

    struct VisitRecord
    {
        int best_discrepancy;
        bool emitted = false;
    };

    // Map iterators remain valid when a better path updates an already queued state.
    using VisitedStates = std::map<molgr::reconstruct::ResonanceStateKey, VisitRecord>;

    /// A pending resonance state with its discrepancy, depth and insertion order.
    struct QueueEntry
    {
        int discrepancy = 0;
        int depth = 0;
        int order = 0;
        std::shared_ptr<OpenBabel::OBMol> omol;
        VisitedStates::iterator state;
    };

    /// Prioritize lower discrepancy, then shorter paths and earlier insertion in the resonance queue.
    struct QueueEntryGreater
    {
        /// Prioritize lower discrepancy, then shorter paths and earlier insertion in the resonance queue.
        /// @param lhs First entry to compare.
        /// @param rhs Second entry to compare.
        /// @return True when the left entry has lower queue priority.
        bool operator()(const QueueEntry &lhs, const QueueEntry &rhs) const
        {
            return std::tie(lhs.discrepancy, lhs.depth, lhs.order) >
                   std::tie(rhs.discrepancy, rhs.depth, rhs.order);
        }
    };
}

namespace molgr
{
    namespace reconstruct
    {
        void WalkRadicalResonances(
            const OpenBabel::OBMol &mol,
            int max_depth,
            ResonanceVisitCallback visit)
        {
            if (!visit)
            {
                visit = [](const ResonanceSearchNode &) { return true; };
            }

            const auto [root_key, bond_index_map] = BuildResonanceSearchContext(mol);
            std::set<ResonanceStateKey> seen{root_key};
            std::deque<std::tuple<std::shared_ptr<OpenBabel::OBMol>, ResonanceStateKey, int>> frontier{
                {molgr::utils::CloneMolTopologyShared(mol),
                 root_key,
                 0}};

            while (!frontier.empty())
            {
                auto [current, current_key, depth] = std::move(frontier.front());
                frontier.pop_front();

                const bool should_expand = visit(ResonanceSearchNode{
                    *current,
                    current_key,
                    depth,
                    0,
                    current,
                });
                if (depth >= max_depth || !should_expand)
                {
                    continue;
                }

                const auto moves = EnumerateOneStepResonanceMoves(*current, current_key, bond_index_map);
                for (const auto &move : moves)
                {
                    if (seen.find(move.next_state_key) != seen.end())
                    {
                        continue;
                    }
                    seen.insert(move.next_state_key);
                    frontier.emplace_back(
                        MaterializeOneStepResonancePtr(*current, move.idxs),
                        move.next_state_key,
                        depth + 1);
                }
            }
        }

        void WalkRadicalResonancesLimitedDiscrepancy(
            const OpenBabel::OBMol &mol,
            int max_depth,
            ResonanceVisitCallback visit,
            const LimitedDiscrepancyTraversalConfig &traversal_config,
            const molgr::config::MolGRConfig &config,
            molgr::resonance::TargetSearchCache *cache)
        {
            if (!visit)
            {
                visit = [](const ResonanceSearchNode &) { return true; };
            }

            auto [root_key, bond_index_map] = BuildResonanceSearchContext(mol);
            VisitedStates visited;
            const auto root = visited.emplace(std::move(root_key), VisitRecord{0}).first;
            std::priority_queue<QueueEntry, std::vector<QueueEntry>, QueueEntryGreater> frontier;
            frontier.push(QueueEntry{0, 0, 0, molgr::utils::CloneMolTopologyShared(mol), root});

            int push_order = 0;
            while (!frontier.empty())
            {
                const auto current_entry = frontier.top();
                frontier.pop();

                auto &[state_key, record] = *current_entry.state;
                if (current_entry.discrepancy != record.best_discrepancy)
                {
                    continue;
                }

                bool should_expand = true;
                if (!record.emitted)
                {
                    record.emitted = true;
                    should_expand = visit(ResonanceSearchNode{
                        *current_entry.omol,
                        state_key,
                        current_entry.depth,
                        current_entry.discrepancy,
                        current_entry.omol,
                    });
                }

                if (current_entry.depth >= max_depth || !should_expand)
                {
                    continue;
                }

                using Cache = molgr::resonance::TargetSearchCache;
                std::string key;
                const std::vector<Cache::Move> *saved = nullptr;
                if (cache)
                {
                    // Enumeration prepares ring and aromatic flags even on an empty frontier.
                    molgr::vendor::openbabel_threading::PrepareForSmartsMatching(*current_entry.omol);
                    key = MoveCacheKey(state_key, *current_entry.omol);
                    const auto found = cache->moves.find(key);
                    if (found != cache->moves.end()) saved = &found->second;
                }
                std::vector<IndexedResonanceTraversalMove> selected_moves;
                if (!saved)
                {
                    const auto moves = EnumerateOneStepResonanceMoves(
                        *current_entry.omol, state_key, bond_index_map);
                    selected_moves = SelectLimitedDiscrepancyMoves(
                        *current_entry.omol, moves, traversal_config, config);
                    if (cache && cache->moves.size() < Cache::capacity)
                    {
                        auto &entries = cache->moves[std::move(key)];
                        entries.reserve(selected_moves.size());
                        for (const auto &move : selected_moves)
                        {
                            const auto &target = move.next_state_key.atom_keys[std::get<2>(move.idxs) - 1];
                            entries.push_back({move.idxs, std::get<4>(target)});
                        }
                    }
                }
                const auto count = saved ? saved->size() : selected_moves.size();
                for (std::size_t move_rank = 0; move_rank < count; ++move_rank)
                {
                    const int next_discrepancy =
                        current_entry.discrepancy + static_cast<int>(move_rank);
                    if (next_discrepancy > traversal_config.max_discrepancy)
                    {
                        break;
                    }

                    const auto &atoms = saved ? (*saved)[move_rank].atoms : selected_moves[move_rank].idxs;
                    auto next_key = saved
                        ? molgr::resonance::IncrementResonanceStateKey(
                              state_key, bond_index_map, atoms, (*saved)[move_rank].unresolved)
                        : std::move(selected_moves[move_rank].next_state_key);
                    const auto [next, inserted] = visited.try_emplace(
                        std::move(next_key), VisitRecord{next_discrepancy});
                    if (!inserted && next->second.best_discrepancy <= next_discrepancy)
                    {
                        continue;
                    }
                    next->second.best_discrepancy = next_discrepancy;
                    frontier.push(QueueEntry{
                        next_discrepancy,
                        current_entry.depth + 1,
                        ++push_order,
                        MaterializeOneStepResonancePtr(*current_entry.omol, atoms),
                        next,
                    });
                }
            }
        }

        std::vector<OpenBabel::OBMol> GetRadicalResonances(const OpenBabel::OBMol &mol, int max_depth)
        {
            std::vector<OpenBabel::OBMol> resonances;
            WalkRadicalResonances(
                mol,
                max_depth,
                [&resonances](const ResonanceSearchNode &node)
                {
                    std::lock_guard<std::recursive_mutex> lock(
                        molgr::vendor::openbabel_threading::NativeOpenBabelMutex());
                    resonances.push_back(node.omol);
                    return true;
                });
            return resonances;
        }

        std::vector<OpenBabel::OBMol> GetRadicalResonancesLimitedDiscrepancy(
            const OpenBabel::OBMol &mol,
            int max_depth,
            const LimitedDiscrepancyTraversalConfig &traversal_config,
            const molgr::config::MolGRConfig &config)
        {
            std::vector<OpenBabel::OBMol> resonances;
            WalkRadicalResonancesLimitedDiscrepancy(
                mol,
                max_depth,
                [&resonances](const ResonanceSearchNode &node)
                {
                    std::lock_guard<std::recursive_mutex> lock(
                        molgr::vendor::openbabel_threading::NativeOpenBabelMutex());
                    resonances.push_back(node.omol);
                    return true;
                },
                traversal_config,
                config);
            return resonances;
        }
    }
}
