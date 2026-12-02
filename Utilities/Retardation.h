#ifndef PAR2_RETARDATION_H // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
#define PAR2_RETARDATION_H // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
#include <cmath> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
#include <limits> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
#include "Checkpoint.h" // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
namespace par2 // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
{ // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    template<typename T> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    struct RetardationGroup // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        unsigned int count; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        T factor; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    }; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    template<typename T> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    using RetardationGroups = std::vector<std::vector<RetardationGroup<T>>>; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.

    template<typename T> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    void validateRetardation(const RetardationGroups<T>& groups, // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                             const std::vector<unsigned int>& rates) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        if (groups.empty()) return; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        if (groups.size() != rates.size()) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            throw std::invalid_argument("particles.retardation must have one group list per source."); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        for (std::size_t source = 0; source < rates.size(); ++source) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            std::uint64_t total = 0; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            for (const auto& group : groups[source]) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                if (!std::isfinite(group.factor) || group.factor < T(1)) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                    throw std::invalid_argument("Retardation factors must be finite and >= 1."); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                total += group.count; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                if (total > rates[source]) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                    throw std::invalid_argument("Retardation group counts must sum to their source rate/N."); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            if (total != rates[source]) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                throw std::invalid_argument("Retardation group counts must sum to their source rate/N."); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    template<typename T> // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    std::uint64_t retardationSignature(const RetardationGroups<T>& groups) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        if (groups.empty()) return 0; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        auto hash = checkpoint::hashValue(UINT64_C(14695981039346656037), groups.size()); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        for (const auto& source : groups) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            hash = checkpoint::hashValue(hash, source.size()); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            for (const auto& group : source) // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            { // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                hash = checkpoint::hashValue(hash, group.count); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
                hash = checkpoint::hashValue(hash, group.factor); // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
            } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
        return hash == 0 ? 1 : hash; // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
    } // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
} // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
#endif // RETARDATION MODIFICATION: Define and validate fixed per-source retardation groups.
