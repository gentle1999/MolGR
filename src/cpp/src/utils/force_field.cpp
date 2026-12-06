#include "molgr/utils/force_field.h"

#include "molgr/utils/conversions.h"
#include "molgr/utils/electrons.h"
#include "molgr/utils/lru_cache.h"
#include "molgr/utils/perf.h"
#include "molgr/vendor/forcefielduff.h"
#include "molgr/vendor/openbabel_threading.h"

#include <openbabel/atom.h>
#include <openbabel/bond.h>
#include "molgr/compat/openbabel_iter.h"

#include <algorithm>
#include <array>
#include <optional>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace
{
    constexpr double kCoordinateScale = 1000000.0;
    constexpr std::size_t kDefaultForceFieldCacheMaxSize = 4096;
    using Clock = std::chrono::steady_clock;

    /// Access a molecule through Open Babel's non-const inspection API.
    /// @param mol Molecular graph supplying the coordinates, connectivity and atom labels.
    /// @return Borrowed mutable reference to the same molecule.
    OpenBabel::OBMol &MutableMol(const OpenBabel::OBMol &mol)
    {
        return const_cast<OpenBabel::OBMol &>(mol);
    }

    /// Quantize a coordinate to the integer grid used in force-field cache keys.
    /// @param value Cartesian coordinate in angstroms.
    /// @return Integer coordinate used when comparing scoring fingerprints.
    std::int64_t QuantizedCoordinate(double value)
    {
        return static_cast<std::int64_t>(std::llround(value * kCoordinateScale));
    }

    /// Normalize the case of a force-field name or energy unit for comparison.
    /// @param value Name to convert to lowercase.
    /// @return Normalized string.
    std::string Lowercase(std::string value)
    {
        std::transform(
            value.begin(),
            value.end(),
            value.begin(),
            [](unsigned char ch)
            {
                return static_cast<char>(std::tolower(ch));
            });
        return value;
    }

    /// Normalize the case of a force-field name or energy unit for comparison.
    /// @param value Name to convert to uppercase.
    /// @return Normalized string.
    std::string Uppercase(std::string value)
    {
        std::transform(
            value.begin(),
            value.end(),
            value.begin(),
            [](unsigned char ch)
            {
                return static_cast<char>(std::toupper(ch));
            });
        return value;
    }

    /// Strip surrounding whitespace from the supplied string.
    /// @param value String to trim.
    /// @return Normalized string.
    std::string Trim(const std::string &value)
    {
        const auto begin = std::find_if_not(
            value.begin(),
            value.end(),
            [](unsigned char ch)
            {
                return std::isspace(ch) != 0;
            });
        const auto end = std::find_if_not(
            value.rbegin(),
            value.rend(),
            [](unsigned char ch)
            {
                return std::isspace(ch) != 0;
            }).base();
        if (begin >= end)
        {
            return {};
        }
        return std::string(begin, end);
    }

    /// @param raw_energy Energy in the evaluator's reported unit.
    /// @param raw_unit Unit accompanying the calculated energy.
    /// @return The energy in kJ/mol after interpreting the force field's reported unit.
    double ForceFieldEnergyToKjMol(double raw_energy, const std::string &raw_unit)
    {
        const std::string unit = Lowercase(Trim(raw_unit));
        if (unit == "kj/mol")
        {
            return raw_energy;
        }
        if (unit == "kcal/mol")
        {
            return raw_energy * 4.184;
        }
        throw std::runtime_error("Unsupported force-field energy unit: " + raw_unit);
    }

    /// Count atoms other than hydrogen in the molecular graph.
    /// @param mol Molecular graph on which the operation acts.
    /// @return Number of atoms with atomic number other than one.
    int CountHeavyAtoms(OpenBabel::OBMol &mol)
    {
        int count = 0;
        FOR_ATOMS_OF_MOL(atom_iter, mol)
        {
            if (atom_iter->GetAtomicNum() != 1)
            {
                ++count;
            }
        }
        return count;
    }

    void AppendValue(std::string &out, int value);
    void AppendValue(std::string &out, std::int64_t value);
    void AppendValue(std::string &out, bool value);

    /// @param force_field Force field to prepare for evaluation.
    /// @return A new evaluator for a supported force field, or null for an unsupported name.
    std::unique_ptr<OpenBabel::MolgrForceFieldUFF> MakeForceFieldInstance(
        const std::string &force_field)
    {
        if (force_field != "uff")
        {
            return nullptr;
        }
        return std::make_unique<OpenBabel::MolgrForceFieldUFF>();
    }

    using SetupBond = std::array<int, 4>;

    struct SetupKeys
    {
        // Exact typing environment, with undirected bonds sorted by endpoint.
        std::vector<std::array<int, 6>> atoms;
        std::vector<SetupBond> bonds;
        // Open Babel compares atom degrees and bond records in input order.
        std::vector<std::array<int, 2>> openbabel_atoms;
        std::vector<SetupBond> openbabel_bonds;

        bool RequiresReset(const SetupKeys &previous) const
        {
            return openbabel_atoms == previous.openbabel_atoms &&
                   openbabel_bonds == previous.openbabel_bonds &&
                   (atoms != previous.atoms || bonds != previous.bonds);
        }

        // Only the optional atom typing LRU needs a string key.
        std::string AtomTypingKey() const
        {
            std::string key;
            key.reserve(32 + atoms.size() * 28 + bonds.size() * 24);
            const auto append_records = [&](const auto &records)
            {
                AppendValue(key, static_cast<int>(records.size()));
                key.push_back(':');
                for (const auto &record : records)
                {
                    for (int field : record)
                    {
                        AppendValue(key, field);
                        key.push_back(',');
                    }
                    key.back() = ';';
                }
            };
            key += "A";
            append_records(atoms);
            key += "|B";
            append_records(bonds);
            return key;
        }
    };

    struct ReusableForceField
    {
        std::unique_ptr<OpenBabel::MolgrForceFieldUFF> instance;
        std::optional<SetupKeys> previous;
    };

    SetupKeys BuildSetupKeys(OpenBabel::OBMol &mol)
    {
        molgr::vendor::openbabel_threading::EnsureHybridizationPerceived(mol);
        molgr::vendor::openbabel_threading::PrepareForceFieldAromaticity(mol);
        SetupKeys keys;
        keys.atoms.reserve(mol.NumAtoms());
        keys.openbabel_atoms.reserve(mol.NumAtoms());
        FOR_ATOMS_OF_MOL(atom, mol)
        {
            const int element = atom->GetAtomicNum();
            const int degree = atom->GetExplicitDegree();
            keys.atoms.push_back({element, atom->GetFormalCharge(),
                                  molgr::utils::GetUnpairedElectronCount(*atom),
                                  static_cast<int>(atom->GetHyb()), degree, atom->IsAromatic()});
            keys.openbabel_atoms.push_back({element, degree});
        }

        keys.bonds.reserve(mol.NumBonds());
        keys.openbabel_bonds.reserve(mol.NumBonds());
        FOR_BONDS_OF_MOL(bond, mol)
        {
            const int begin = bond->GetBeginAtomIdx();
            const int end = bond->GetEndAtomIdx();
            const int order = bond->GetBondOrder();
            keys.bonds.push_back({std::min(begin, end), std::max(begin, end), order,
                                  bond->IsAromatic()});
            keys.openbabel_bonds.push_back({static_cast<int>(bond->GetIdx()), order,
                                            keys.atoms[begin - 1][0], keys.atoms[end - 1][0]});
        }
        std::sort(keys.bonds.begin(), keys.bonds.end());
        return keys;
    }

    /// @param force_field Force field to prepare for evaluation.
    /// @return The current thread's reusable evaluator for this force-field name.
    ReusableForceField &ThreadLocalForceField(
        const std::string &force_field)
    {
        // Open Babel force-field destructors are not safe during external
        // worker-thread teardown. Keep this bounded cache alive until process
        // exit instead of invoking Open Babel destructors from TLS teardown.
        thread_local auto *force_fields = new std::unordered_map<std::string, ReusableForceField>();
        ReusableForceField &entry = (*force_fields)[force_field];
        if (entry.instance == nullptr)
        {
            entry.instance = MakeForceFieldInstance(force_field);
            if (entry.instance != nullptr)
            {
                entry.instance->SetLogLevel(OBFF_LOGLVL_NONE);
            }
        }
        return entry;
    }

    /// Invalidate the force-field setup before the next molecular evaluation.
    /// @param force_field Force field to prepare for evaluation.
    void ResetForceFieldSetup(OpenBabel::OBForceField &force_field)
    {
        // OpenBabel's coarse setup check ignores some graph and charge details.
        // Reset the reusable MolGR UFF instance when those hidden details changed.
        OpenBabel::OBMol empty_mol;
        force_field.Setup(empty_mol);
    }

    /// Reset stale setup data when a cached evaluator would otherwise reuse the wrong atom typing.
    /// @param entry Thread-local evaluator and its most recent setup fingerprints.
    /// @param keys Exact and Open Babel fingerprints of the working graph.
    void PrepareReusableForceFieldForSetup(ReusableForceField &entry, const SetupKeys &keys)
    {
        if (entry.instance && entry.previous && keys.RequiresReset(*entry.previous))
        {
            ResetForceFieldSetup(*entry.instance);
            entry.previous.reset();
        }
    }

    /// Append a field delimiter to the molecular score key.
    /// @param out Buffer to which the encoded field is appended.
    void AppendSeparator(std::string &out)
    {
        out.push_back('|');
    }

    /// Encode one field in the force-field score key.
    /// @param out Buffer to which the encoded field is appended.
    /// @param value Field value to append to the key.
    void AppendValue(std::string &out, int value)
    {
        out += std::to_string(value);
    }

    /// Encode one field in the force-field score key.
    /// @param out Buffer to which the encoded field is appended.
    /// @param value Field value to append to the key.
    void AppendValue(std::string &out, std::int64_t value)
    {
        out += std::to_string(value);
    }

    /// Encode one field in the force-field score key.
    /// @param out Buffer to which the encoded field is appended.
    /// @param value Field value to append to the key.
    void AppendValue(std::string &out, bool value)
    {
        out.push_back(value ? '1' : '0');
    }

    /// @param score_key Molecular fingerprint for reusing an evaluation with the same electronic state.
    /// @param config Settings for the current reconstruction or scoring operation.
    /// @return A cache key combining the molecular scoring environment and force-field settings.
    std::string BuildForceFieldEvaluationCacheKeyFromScoreKey(
        const std::string &score_key,
        const molgr::config::MolGRConfig &config)
    {
        std::string key = score_key;
        key += "|uff|vendor";
        (void)config;
        return key;
    }

    /// @param mol Molecular graph supplying the coordinates, connectivity and atom labels.
    /// @param config Settings for the current reconstruction or scoring operation.
    /// @return A cache key combining the molecular scoring environment and force-field settings.
    std::string BuildForceFieldEvaluationCacheKey(
        const OpenBabel::OBMol &mol,
        const molgr::config::MolGRConfig &config)
    {
        return BuildForceFieldEvaluationCacheKeyFromScoreKey(
            molgr::scoring::BuildScoreKey(mol),
            config);
    }

    /// @return The shared bounded cache of force-field evaluations.
    molgr::utils::StringLruCache<molgr::scoring::ForceFieldEvaluation> &
    ForceFieldEvaluationCache()
    {
        static molgr::utils::StringLruCache<molgr::scoring::ForceFieldEvaluation> cache(
            kDefaultForceFieldCacheMaxSize);
        return cache;
    }

    /// Evaluate the configured force field directly and record setup, energy and failure information.
    /// @param mol Molecular graph supplying the coordinates, connectivity and atom labels.
    /// @param config Settings for the current reconstruction or scoring operation.
    /// @return Force-field evaluation including energy and its unit.
    molgr::scoring::ForceFieldEvaluation EvaluateForceFieldUncached(
        const OpenBabel::OBMol &mol,
        const molgr::config::MolGRConfig &config)
    {
        auto *timing_reducer = molgr::pipeline::perf::GetActiveRunTimingReducer();
        const auto total_started = Clock::now();
        const bool contains_metals = molgr::scoring::ContainsMetalAtoms(mol);

        const auto prepare_started = Clock::now();
        OpenBabel::OBMol working_mol = molgr::utils::CloneMolTopologyOnly(mol);
        molgr::vendor::openbabel_threading::SetAromaticPerceived(working_mol, false);
        const int atom_count = static_cast<int>(working_mol.NumAtoms());
        const int heavy_atom_count = CountHeavyAtoms(working_mol);
        if (timing_reducer != nullptr)
        {
            timing_reducer->AddForceFieldPrepareMs(
                std::chrono::duration<double, std::milli>(Clock::now() - prepare_started).count());
        }

        bool setup_ok = false;
        double raw_energy = 0.0;
        std::string raw_unit;
        double setup_ms = 0.0;
        double energy_ms = 0.0;
        const std::string candidate_force_field_name = "uff";

        const auto setup_key_started = Clock::now();
        auto keys = BuildSetupKeys(working_mol);
        const bool cache_types = config.cpp_backend.enable_uff_atom_typing_cache;
        auto typing_key = cache_types ? keys.AtomTypingKey() : std::string{};
        if (timing_reducer != nullptr)
        {
            timing_reducer->AddForceFieldSetupKeyMs(
                std::chrono::duration<double, std::milli>(
                    Clock::now() - setup_key_started)
                    .count());
        }

        ReusableForceField &reusable_force_field =
            ThreadLocalForceField(candidate_force_field_name);
        PrepareReusableForceFieldForSetup(reusable_force_field, keys);

        OpenBabel::MolgrForceFieldUFF *force_field_ptr =
            reusable_force_field.instance.get();
        if (force_field_ptr == nullptr)
        {
            throw std::runtime_error(
                "Could not evaluate fixed UFF force-field energy: unavailable");
        }
        force_field_ptr->SetLogLevel(OBFF_LOGLVL_NONE);
        force_field_ptr->ConfigureAtomTypingCache(cache_types, std::move(typing_key));
        const auto setup_started = Clock::now();
        setup_ok = force_field_ptr->Setup(working_mol);
        if (setup_ok)
        {
            force_field_ptr->CopyPerceivedHybridizationTo(working_mol);
        }
        setup_ms =
            std::chrono::duration<double, std::milli>(Clock::now() - setup_started).count();
        reusable_force_field.previous = std::move(keys);
        if (setup_ok)
        {
            const auto energy_started = Clock::now();
            raw_energy = force_field_ptr->EnergyForRanking();
            energy_ms =
                std::chrono::duration<double, std::milli>(Clock::now() - energy_started).count();
            raw_unit = force_field_ptr->GetUnit();
        }
        if (timing_reducer != nullptr)
        {
            timing_reducer->AddForceFieldSetupMs(setup_ms);
        }
        if (!setup_ok)
        {
            throw std::runtime_error("Could not evaluate fixed UFF force-field energy: setup_failed");
        }

        if (timing_reducer != nullptr)
        {
            timing_reducer->AddForceFieldEnergyMs(energy_ms);
            timing_reducer->AddForceFieldCalls(1.0);
            timing_reducer->AddForceFieldTotalMs(
                std::chrono::duration<double, std::milli>(Clock::now() - total_started).count());
        }
        return molgr::scoring::ForceFieldEvaluation{
            raw_energy,
            raw_unit,
            ForceFieldEnergyToKjMol(raw_energy, raw_unit),
            atom_count,
            heavy_atom_count,
            contains_metals,
        };
    }
}

namespace molgr
{
    namespace scoring
    {
        std::string BuildScoreKey(const OpenBabel::OBMol &mol)
        {
            OpenBabel::OBMol &mutable_mol = MutableMol(mol);
            molgr::vendor::openbabel_threading::EnsureHybridizationPerceived(mutable_mol);
            std::string key;
            key.reserve(
                32 +
                static_cast<std::size_t>(mutable_mol.NumAtoms()) * 60 +
                static_cast<std::size_t>(mutable_mol.NumBonds()) * 24);

            key += "A";
            AppendValue(key, static_cast<int>(mutable_mol.NumAtoms()));
            key.push_back(':');
            FOR_ATOMS_OF_MOL(atom_iter, mutable_mol)
            {
                const OpenBabel::OBAtom &atom = *atom_iter;
                AppendValue(key, static_cast<int>(atom.GetAtomicNum()));
                key.push_back(',');
                AppendValue(key, atom.GetFormalCharge());
                key.push_back(',');
                AppendValue(key, molgr::utils::GetUnpairedElectronCount(atom));
                key.push_back(',');
                AppendValue(key, static_cast<int>(atom.GetHyb()));
                key.push_back(',');
                AppendValue(key, QuantizedCoordinate(atom.GetX()));
                key.push_back(',');
                AppendValue(key, QuantizedCoordinate(atom.GetY()));
                key.push_back(',');
                AppendValue(key, QuantizedCoordinate(atom.GetZ()));
                key.push_back(',');
                AppendValue(
                    key,
                    molgr::vendor::openbabel_threading::AtomIsAromatic(
                        const_cast<OpenBabel::OBAtom &>(atom)));
                key.push_back(';');
            }

            std::vector<std::tuple<int, int, int, bool>> bond_keys;
            bond_keys.reserve(static_cast<std::size_t>(mutable_mol.NumBonds()));
            FOR_BONDS_OF_MOL(bond_iter, mutable_mol)
            {
                int begin_idx = bond_iter->GetBeginAtom()->GetIdx();
                int end_idx = bond_iter->GetEndAtom()->GetIdx();
                if (begin_idx > end_idx)
                {
                    std::swap(begin_idx, end_idx);
                }
                bond_keys.emplace_back(
                    begin_idx,
                    end_idx,
                    bond_iter->GetBondOrder(),
                    molgr::vendor::openbabel_threading::BondIsAromatic(*bond_iter));
            }
            std::sort(bond_keys.begin(), bond_keys.end());

            AppendSeparator(key);
            key += "B";
            AppendValue(key, static_cast<int>(bond_keys.size()));
            key.push_back(':');
            for (const auto &bond_key : bond_keys)
            {
                AppendValue(key, std::get<0>(bond_key));
                key.push_back(',');
                AppendValue(key, std::get<1>(bond_key));
                key.push_back(',');
                AppendValue(key, std::get<2>(bond_key));
                key.push_back(',');
                AppendValue(key, std::get<3>(bond_key));
                key.push_back(';');
            }
            return key;
        }

        std::string BuildMetalStateKey(const std::vector<molgr::MetalAtomPosition> &metal_states)
        {
            std::ostringstream oss;
            for (const auto &metal_state : metal_states)
            {
                oss << metal_state.idx << ','
                    << metal_state.element_idx << ','
                    << metal_state.valence << ','
                    << metal_state.radical_num << ','
                    << QuantizedCoordinate(metal_state.position_x) << ','
                    << QuantizedCoordinate(metal_state.position_y) << ','
                    << QuantizedCoordinate(metal_state.position_z) << ';';
            }
            return oss.str();
        }

        bool ContainsMetalAtoms(const OpenBabel::OBMol &mol)
        {
            OpenBabel::OBMol &mutable_mol = MutableMol(mol);
            FOR_ATOMS_OF_MOL(atom_iter, mutable_mol)
            {
                if (atom_iter->IsMetal())
                {
                    return true;
                }
            }
            return false;
        }

        OpenBabel::OBMol StripMetalAtoms(const OpenBabel::OBMol &mol)
        {
            OpenBabel::OBMol stripped = molgr::utils::CloneMolTopologyOnly(mol);
            std::vector<unsigned int> metal_indices;
            FOR_ATOMS_OF_MOL(atom_iter, stripped)
            {
                if (atom_iter->IsMetal())
                {
                    metal_indices.push_back(atom_iter->GetIdx());
                }
            }
            if (metal_indices.empty())
            {
                return stripped;
            }

            stripped.BeginModify();
            for (auto it = metal_indices.rbegin(); it != metal_indices.rend(); ++it)
            {
                OpenBabel::OBAtom *atom = stripped.GetAtom(*it);
                if (atom != nullptr)
                {
                    stripped.DeleteAtom(atom);
                }
            }
            stripped.EndModify();
            return stripped;
        }

        ForceFieldEvaluation EvaluateForceField(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            auto *timing_reducer = molgr::pipeline::perf::GetActiveRunTimingReducer();
            const auto cache_key_started = Clock::now();
            const std::string cache_key =
                BuildForceFieldEvaluationCacheKey(mol, config);
            if (timing_reducer != nullptr)
            {
                timing_reducer->AddForceFieldCacheKeyMs(
                    std::chrono::duration<double, std::milli>(Clock::now() - cache_key_started).count());
            }
            ForceFieldEvaluation cached;
            if (ForceFieldEvaluationCache().Get(cache_key, cached))
            {
                return cached;
            }
            const ForceFieldEvaluation evaluation =
                EvaluateForceFieldUncached(mol, config);
            ForceFieldEvaluationCache().Put(cache_key, evaluation);
            return evaluation;
        }

        /// Reuse a cached evaluation for the supplied molecular key or evaluate and cache the molecule.
        /// @param mol Molecular graph supplying the coordinates, connectivity and atom labels.
        /// @param score_key Molecular fingerprint for reusing an evaluation with the same electronic state.
        /// @param config Settings for the current reconstruction or scoring operation.
        /// @return Force-field evaluation including energy and its unit.
        ForceFieldEvaluation EvaluateForceFieldWithScoreKey(
            const OpenBabel::OBMol &mol,
            const std::string &score_key,
            const molgr::config::MolGRConfig &config)
        {
            auto *timing_reducer = molgr::pipeline::perf::GetActiveRunTimingReducer();
            const auto cache_key_started = Clock::now();
            const std::string cache_key =
                BuildForceFieldEvaluationCacheKeyFromScoreKey(score_key, config);
            if (timing_reducer != nullptr)
            {
                timing_reducer->AddForceFieldCacheKeyMs(
                    std::chrono::duration<double, std::milli>(Clock::now() - cache_key_started).count());
            }
            ForceFieldEvaluation cached;
            if (ForceFieldEvaluationCache().Get(cache_key, cached))
            {
                return cached;
            }
            const ForceFieldEvaluation evaluation =
                EvaluateForceFieldUncached(mol, config);
            ForceFieldEvaluationCache().Put(cache_key, evaluation);
            return evaluation;
        }

        std::tuple<std::size_t, std::size_t, std::size_t> ForceFieldEvaluationCacheInfo()
        {
            return ForceFieldEvaluationCache().Info();
        }

        void ForceFieldEvaluationCacheClear()
        {
            ForceFieldEvaluationCache().Clear();
        }

        ForceFieldEvaluation OrganicForceFieldEvaluation(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            if (ContainsMetalAtoms(mol))
            {
                throw std::runtime_error(
                    "Organic force-field evaluation only supports metal-free molecules.");
            }
            return EvaluateForceField(mol, config);
        }

        ForceFieldEvaluation OrganicForceFieldEvaluationWithScoreKey(
            const OpenBabel::OBMol &mol,
            const std::string &score_key,
            const molgr::config::MolGRConfig &config)
        {
            if (ContainsMetalAtoms(mol))
            {
                throw std::runtime_error(
                    "Organic force-field evaluation only supports metal-free molecules.");
            }
            return EvaluateForceFieldWithScoreKey(mol, score_key, config);
        }

        ForceFieldEvaluation CombinedForceFieldEvaluation(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            return EvaluateForceField(mol, config);
        }

        ForceFieldEvaluation SelectionForceFieldEvaluation(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            if (ContainsMetalAtoms(mol))
            {
                const OpenBabel::OBMol stripped = StripMetalAtoms(mol);
                return EvaluateForceField(stripped, config);
            }
            return EvaluateForceField(mol, config);
        }

        double OrganicForceFieldEnergy(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            return OrganicForceFieldEvaluation(mol, config).energy_kj_mol;
        }

        double CombinedForceFieldEnergy(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            return CombinedForceFieldEvaluation(mol, config).energy_kj_mol;
        }

        double SelectionForceFieldEnergy(
            const OpenBabel::OBMol &mol,
            const molgr::config::MolGRConfig &config)
        {
            return SelectionForceFieldEvaluation(mol, config).energy_kj_mol;
        }
    }
}
