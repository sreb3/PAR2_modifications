// MODIFICATION: CONTINUOUS - Inclusive source windows share one schedule for
// initial releases, continuous injection, population prediction, and restart identity.
#ifndef PAR2_SOURCE_SCHEDULE_H
#define PAR2_SOURCE_SCHEDULE_H

#include <algorithm>
#include <limits>
#include <utility>
#include "Checkpoint.h"

namespace par2
{
    struct SourceSchedule
    {
        using Interval = std::pair<int, int>;
        std::vector<unsigned int> rates;
        std::vector<std::vector<Interval>> times;

        // MODIFICATION: CONTINUOUS - Normalize windows to a sorted union so
        // overlapping or duplicate intervals never inject a source twice per step.
        SourceSchedule(std::vector<unsigned int> sourceRates,
                       std::vector<std::vector<Interval>> sourceTimes)
            : rates(std::move(sourceRates)), times(std::move(sourceTimes))
        {
            if (rates.empty() || rates.size() != times.size())
                throw std::invalid_argument("rate and times must have the same nonzero length.");
            bool positive = false;
            for (std::size_t i = 0; i < rates.size(); ++i)
            {
                positive = positive || rates[i] > 0;
                if (rates[i] > static_cast<unsigned int>(std::numeric_limits<int>::max()) || times[i].empty())
                    throw std::invalid_argument("Each rate must be within range and each source needs an interval.");
                std::sort(times[i].begin(), times[i].end());
                std::vector<Interval> merged;
                for (const auto& interval : times[i])
                {
                    if (interval.first < 0 || interval.second < interval.first)
                        throw std::invalid_argument("Source windows require 0 <= start <= end.");
                    if (!merged.empty() && interval.first <= merged.back().second)
                        merged.back().second = std::max(merged.back().second, interval.second);
                    else
                        merged.push_back(interval);
                }
                times[i].swap(merged);
            }
            if (!positive)
                throw std::invalid_argument("At least one source rate must be positive.");
        }

        // MODIFICATION: CONTINUOUS - Return the per-source release before output at step.
        std::vector<unsigned int> countsAt(int step) const
        {
            std::vector<unsigned int> counts(rates.size(), 0);
            for (std::size_t i = 0; i < rates.size(); ++i)
                for (const auto& interval : times[i])
                    if (interval.first <= step && step <= interval.second)
                    {
                        counts[i] = rates[i];
                        break;
                    }
            return counts;
        }

        // MODIFICATION: CONTINUOUS - Predict the post-release population at
        // any absolute step without iterating through all simulation timesteps.
        int populationAt(int step) const
        {
            std::uint64_t total = 0;
            for (std::size_t i = 0; i < rates.size(); ++i)
                for (const auto& interval : times[i])
                {
                    if (step < interval.first) break;
                    const std::uint64_t length = static_cast<std::uint64_t>(
                        std::min(step, interval.second) - interval.first) + 1;
                    const std::uint64_t count = length * rates[i];
                    if (count > static_cast<std::uint64_t>(std::numeric_limits<int>::max()) - total)
                        throw std::invalid_argument("Scheduled particle population exceeds the supported integer range.");
                    total += count;
                }
            return static_cast<int>(total);
        }

        // MODIFICATION: CONTINUOUS - Include the release schedule in exact
        // checkpoint compatibility without tying it to the run's final timestep.
        std::uint64_t signature() const
        {
            std::uint64_t hash = UINT64_C(14695981039346656037);
            hash = checkpoint::hashValue(hash, static_cast<std::uint64_t>(rates.size()));
            for (std::size_t i = 0; i < rates.size(); ++i)
            {
                hash = checkpoint::hashValue(hash, rates[i]);
                hash = checkpoint::hashValue(hash, static_cast<std::uint64_t>(times[i].size()));
                for (const auto& interval : times[i])
                {
                    hash = checkpoint::hashValue(hash, interval.first);
                    hash = checkpoint::hashValue(hash, interval.second);
                }
            }
            return hash;
        }
    };
}

#endif
