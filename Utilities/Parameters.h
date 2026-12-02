/**
* @file Parameters.h
* @brief Parse the YAML configuration file using the yaml-cpp library
*        and create the simulation parameters.
*
* @author Calogero B. Rizzo
*
* @copyright This file is part of the PAR2 software.
*            Copyright (C) 2018 Calogero B. Rizzo
*
* @license This program is free software: you can redistribute it and/or modify
*          it under the terms of the GNU General Public License as published by
*          the Free Software Foundation, either version 3 of the License, or
*          (at your option) any later version.
*
*          This program is distributed in the hope that it will be useful,
*          but WITHOUT ANY WARRANTY; without even the implied warranty of
*          MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*          GNU General Public License for more details.
*
*          You should have received a copy of the GNU General Public License
*          along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef PAR2_PARAMETERS_H
#define PAR2_PARAMETERS_H

#include <yaml-cpp/yaml.h>
#include <sstream>
#include <string>
#include <ctime>
#include <iostream>
#include <exception>
// RESTART MODIFICATION: Validate finite timestep values and make assertions self-contained.
#include <cmath>
#include <cassert>
// RESTART MODIFICATION: Seed approximate restarts independently when no seed is supplied.
#include <random>
// MULTI-SOURCE MODIFICATION: Parse source geometry and bounded per-source counts on the CPU.
#include <vector>
#include <limits>
#include "../Geometry/Box.h"
// MODIFICATION: CONTINUOUS - Interpret initial and timed sources with one schedule.
#include "SourceSchedule.h" // RETARDATION MODIFICATION: Read optional per-source retardation groups.
#include "Retardation.h" // RETARDATION MODIFICATION: Read optional per-source retardation groups.

namespace par2
{
    /**
    * @struct yaml_invalid_argument
    * @brief Custom exception for YAML invalid argument.
    */
    struct yaml_invalid_argument : public std::runtime_error
    {
        using std::runtime_error::runtime_error;
    };

    /**
    * @class Parameters
    * @brief Interface between the YAML input file and PAR2.
    * @tparam T Float number precision
    */
    template<typename T>
    class Parameters
    {
    public:

        /**
        * @brief Constructor.
        * @param fileName Path to the YAML configuration file.
        */
        Parameters(const std::string& fileName)
        {
            try
            {
                config = YAML::LoadFile(fileName);
            }
            catch(const std::exception& e)
            {
                std::stringstream errorMessage;
                errorMessage << "Error in the YAML configuration file "
                             << fileName << " (" << e.what() << ")";
                throw std::runtime_error(errorMessage.str());
            }
        }

        // GRID PARAMETERS

        /**
        * @brief Number of cells in x direction.
        */
        int nx() const
        {
            return config["grid"]["dimension"][0].as<int>();
        }

        /**
        * @brief Number of cells in y direction.
        */
        int ny() const
        {
            return config["grid"]["dimension"][1].as<int>();
        }

        /**
        * @brief Number of cells in z direction.
        */
        int nz() const
        {
            return config["grid"]["dimension"][2].as<int>();
        }

        /**
        * @brief Size of cell in x direction.
        */
        T dx() const
        {
            return config["grid"]["cell size"][0].as<T>();
        }

        /**
        * @brief Size of cell in y direction.
        */
        T dy() const
        {
            return config["grid"]["cell size"][1].as<T>();
        }

        /**
        * @brief Size of cell in z direction.
        */
        T dz() const
        {
            return config["grid"]["cell size"][2].as<T>();
        }

        // PHYSICS PARAMETERS

        /**
        * @brief Effective porosity.
        */
        T rho() const
        {
            return config["physics"]["porosity"].as<T>();
        }

        /**
        * @brief Effective molecular diffusion.
        */
        T Dm() const
        {
            return config["physics"]["molecular diffusion"].as<T>();
        }

        /**
        * @brief Longitudinal dispersivity.
        */
        T alphaL() const
        {
            return config["physics"]["longitudinal dispersivity"].as<T>();
        }

        /**
        * @brief Transverse dispersivity.
        */
        T alphaT() const
        {
            return config["physics"]["transverse dispersivity"].as<T>();
        }

        /**
        * @brief Type of velocity to import.
        */
        std::string velType() const
        {
            return config["physics"]["velocity"]["type"].as<std::string>();
        }

        /**
        * @brief Path to the file containing the velocity.
        */
        std::string velPath() const
        {
            return config["physics"]["velocity"]["file"].as<std::string>();
        }

        // SIMULATION PARAMETERS

        /**
        * @brief Number of particles.
        */
        // MODIFICATION: CONTINUOUS - Restarts load the population already
        // released through their saved timestep, rather than all future particles.
        int nParticles() const
        {
            return sourceSchedule().populationAt(restartStart());
        }

        // MODIFICATION: CONTINUOUS - rate replaces N for timed sources;
        // legacy N remains an alias for an initial release at timestep zero.
        std::vector<unsigned int> sourceParticleCounts() const
        {
            const auto particles = config["simulation"]["particles"];
            if (particles["rate"].IsDefined() && particles["N"].IsDefined())
                throw yaml_invalid_argument("Specify rate or legacy N, not both.");
            const auto node = particles["rate"].IsDefined() ? particles["rate"] : particles["N"];
            std::vector<unsigned int> counts;
            const auto append = [&counts](const YAML::Node& value) {
                const auto count = value.as<long long>();
                if (count < 0 || count > std::numeric_limits<int>::max())
                    throw yaml_invalid_argument("Each source particle count must be a nonnegative integer within range.");
                counts.push_back(static_cast<unsigned int>(count));
            };
            if (node.IsScalar())
                append(node);
            else if (node.IsSequence() && node.size() > 0)
                for (const auto& value : node)
                    append(value);
            else
                throw yaml_invalid_argument("Particle rate/N must be an integer or a nonempty list of integers.");
            return counts;
        }

        RetardationGroups<T> sourceRetardation() const // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
        { // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            const auto node = config["simulation"]["particles"]["retardation"]; // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            if (!node.IsDefined()) return {}; // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            const auto rates = sourceParticleCounts(); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            if (!node.IsSequence() || node.size() != rates.size()) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                throw yaml_invalid_argument("particles.retardation must have one group list per source."); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            RetardationGroups<T> groups(rates.size()); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            for (std::size_t i = 0; i < rates.size(); ++i) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            { // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                if (!node[i].IsSequence()) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                    throw yaml_invalid_argument("Each retardation entry must be a list of {count, factor} groups."); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                for (const auto& entry : node[i]) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                { // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                    if (!entry.IsMap() || !entry["count"].IsScalar() || !entry["factor"].IsScalar()) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                        throw yaml_invalid_argument("Each retardation group needs count and factor."); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                    const auto count = entry["count"].as<long long>(); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                    if (count < 0 || count > std::numeric_limits<int>::max()) // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                        throw yaml_invalid_argument("Retardation group counts must be nonnegative integers within range."); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                    groups[i].push_back({static_cast<unsigned int>(count), entry["factor"].as<T>()}); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
                } // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            } // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            validateRetardation(groups, rates); // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
            return groups; // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.
        } // RETARDATION MODIFICATION: Parse optional particle counts and constant factors for each source.

        // MODIFICATION: CONTINUOUS - Each source has a list of inclusive
        // timestep pairs. Omitting times is supported only for legacy N input.
        SourceSchedule sourceSchedule() const
        {
            const auto particles = config["simulation"]["particles"];
            const auto rates = sourceParticleCounts();
            const auto times = particles["times"];
            std::vector<std::vector<SourceSchedule::Interval>> windows(rates.size());
            if (!times.IsDefined())
            {
                if (particles["rate"].IsDefined())
                    throw yaml_invalid_argument("particles.rate requires matching times and start lists.");
                for (auto& source : windows) source.push_back({0, 0});
            }
            else
            {
                if (!times.IsSequence() || times.size() != rates.size())
                    throw yaml_invalid_argument("rate/N, times, and start must describe the same number of sources.");
                for (std::size_t i = 0; i < rates.size(); ++i)
                {
                    if (!times[i].IsSequence() || times[i].size() == 0)
                        throw yaml_invalid_argument("Each source times entry needs a nonempty list of timestep pairs.");
                    for (const auto& interval : times[i])
                    {
                        if (!interval.IsSequence() || interval.size() != 2)
                            throw yaml_invalid_argument("Each source interval must contain exactly [start, end].");
                        windows[i].push_back({interval[0].as<int>(), interval[1].as<int>()});
                    }
                }
            }
            return SourceSchedule(rates, windows);
        }

        // MODIFICATION: CONTINUOUS - Timed restarts retain source geometry
        // and schedules for future injections; legacy initial-only restarts may omit them.
        bool timedSources() const
        {
            const auto particles = config["simulation"]["particles"];
            return particles["rate"].IsDefined() || particles["times"].IsDefined();
        }

        // MODIFICATION: CONTINUOUS - Check whether geometry is available for future releases.
        bool hasSourceBoxes() const
        {
            return config["simulation"]["particles"]["start"].IsDefined();
        }

        // MODIFICATION: CONTINUOUS - Exact continuation verifies the source
        // schedule and geometry as well as the original physical-model signature.
        std::uint64_t sourceSignature() const
        {
            const auto retardationHash = retardationSignature(sourceRetardation()); // RETARDATION MODIFICATION: Include retardation groups in exact restart compatibility.
            if (!timedSources()) return retardationHash; // RETARDATION MODIFICATION: Include retardation groups in exact restart compatibility.
            auto hash = sourceSchedule().signature();
            for (const auto& box : sourceBoxes())
            {
                const T coordinates[] = {box.p1.x, box.p1.y, box.p1.z,
                                         box.p2.x, box.p2.y, box.p2.z};
                hash = checkpoint::hashBytes(hash, coordinates, sizeof(coordinates));
            }
            return retardationHash == 0 ? hash : checkpoint::hashValue(hash, retardationHash); // RETARDATION MODIFICATION: Bind source geometry and retardation groups to the checkpoint.
        } // RETARDATION MODIFICATION: Bind source geometry and retardation groups to the checkpoint.

        // MULTI-SOURCE MODIFICATION: Accept a list of boxes or the legacy single-box
        // mapping. Each count is paired with the box at the same list position.
        std::vector<Box<T>> sourceBoxes() const
        {
            const auto start = config["simulation"]["particles"]["start"];
            std::vector<Box<T>> boxes;
            const auto append = [&boxes](const YAML::Node& node) {
                if (!node.IsMap() || !node["p1"].IsSequence() || !node["p2"].IsSequence() ||
                    node["p1"].size() != 3 || node["p2"].size() != 3)
                    throw yaml_invalid_argument("Each initial box needs p1 and p2 with exactly three coordinates.");
                Box<T> box = {
                    {node["p1"][0].as<T>(), node["p1"][1].as<T>(), node["p1"][2].as<T>()},
                    {node["p2"][0].as<T>(), node["p2"][1].as<T>(), node["p2"][2].as<T>()}
                };
                if (!box.valid())
                    throw yaml_invalid_argument("Source coordinates must be finite, with p1 <= p2 on every axis.");
                boxes.push_back(box);
            };
            if (start.IsMap())
                append(start);
            else if (start.IsSequence() && start.size() > 0)
                for (const auto& node : start)
                    append(node);
            else
                throw yaml_invalid_argument("particles.start must specify a box or a nonempty list of boxes.");
            // MODIFICATION: CONTINUOUS - Pair boxes with either legacy counts or timed release rates.
            if (boxes.size() != sourceParticleCounts().size())
                throw yaml_invalid_argument("Particle rates/counts and start must specify the same number of sources.");
            return boxes;
        }

        /**
        * @brief First point of the initial volume containing the particles (x).
        */
        T p1x() const
        {
            return config["simulation"]["particles"]["start"]["p1"][0].as<T>();
        }

        /**
        * @brief First point of the initial volume containing the particles (y).
        */
        T p1y() const
        {
            return config["simulation"]["particles"]["start"]["p1"][1].as<T>();
        }

        /**
        * @brief First point of the initial volume containing the particles (z).
        */
        T p1z() const
        {
            return config["simulation"]["particles"]["start"]["p1"][2].as<T>();
        }

        /**
        * @brief Second point of the initial volume containing the particles (x).
        */
        T p2x() const
        {
            return config["simulation"]["particles"]["start"]["p2"][0].as<T>();
        }

        /**
        * @brief Second point of the initial volume containing the particles (y).
        */
        T p2y() const
        {
            return config["simulation"]["particles"]["start"]["p2"][1].as<T>();
        }

        /**
        * @brief Second point of the initial volume containing the particles (z).
        */
        T p2z() const
        {
            return config["simulation"]["particles"]["start"]["p2"][2].as<T>();
        }

        /**
        * @brief Interpolation method.
        */
        std::string interp() const
        {
            if (config["simulation"]["interpolation"])
            {
                return config["simulation"]["interpolation"].as<std::string>();
            }
            return std::string("trilinear");
        }

        /**
        * @brief Time step.
        */
        T dt() const
        {
            return config["simulation"]["dt"].as<T>();
        }

        /**
        * @brief Number of steps.
        */
        int steps() const
        {
            return config["simulation"]["steps"].as<int>();
        }

        /**
        * @brief Seed for pseudo-random number generator.
        */
        long int seed() const
        {
            if (config["simulation"]["seed"])
            {
                return config["simulation"]["seed"].as<long int>();
            }
            // RESTART MODIFICATION: CSV-only restarts need an independent random stream, even
            // when resumed within the same second as the original run.
            if (restart())
                return static_cast<long int>(std::random_device{}());
            return std::time(NULL);
        }

        // RESTART MODIFICATION: Restart is optional; simulation.steps remains the absolute final step.
        bool restart() const
        {
            return config["simulation"]["restart"].IsDefined();
        }

        int restartStart() const
        {
            return restart() ? config["simulation"]["restart"]["start"].as<int>() : 0;
        }

        // RESTART MODIFICATION: Allow a snapshot from another run without changing output paths.
        // Relative paths are resolved against the YAML file by the caller.
        std::string restartPath() const
        {
            if (restart() && config["simulation"]["restart"]["file"])
                return config["simulation"]["restart"]["file"].as<std::string>();
            return snapshotPath(restartStart());
        }

        // RESTART MODIFICATION: Keep postprocessed results from the original run when restarting.
        std::string runCsvPath() const
        {
            std::string path = csvPath();
            if (restart())
            {
                const auto slash = path.find_last_of("/\\");
                auto dot = path.find_last_of('.');
                if (dot == std::string::npos || (slash != std::string::npos && dot < slash))
                    dot = path.size();
                path.insert(dot, ".restart-" + std::to_string(restartStart()));
            }
            return path;
        }

        // RESTART MODIFICATION: Reject invalid schedules before opening outputs or initializing CUDA.
        // FIRST ARRIVAL MODIFICATIONS: The plane spans the domain's complete y/z extent.
        bool firstArrival() const
        {
            const auto plane = config["simulation"]["control plane"];
            return plane.IsDefined() && plane["first arrival"].as<bool>(false);
        }

        T controlPlaneX() const
        {
            return firstArrival() ? config["simulation"]["control plane"]["x"].as<T>() : T(0);
        }

        // FIRST ARRIVAL MODIFICATIONS: Old snapshots require an explicit ordinary-run declaration.
        bool originalRunRestart() const
        {
            return restart() && config["simulation"]["restart"]["original run"].as<bool>(false);
        }

        // FIRST ARRIVAL MODIFICATIONS: Always emit a mode-marked arrivals file;
        // restarted segments use a different filename to preserve their input run's log.
        std::string arrivalsPath() const
        {
            const auto arrivals = config["output"]["arrivals"];
            std::string path = arrivals.IsDefined() ? arrivals["file"].as<std::string>() : "arrivals.csv";
            if (restart())
            {
                const auto slash = path.find_last_of("/\\");
                auto dot = path.find_last_of('.');
                if (dot == std::string::npos || (slash != std::string::npos && dot < slash)) dot = path.size();
                path.insert(dot, ".restart-" + std::to_string(restartStart()));
            }
            return path;
        }

        // FIRST ARRIVAL MODIFICATIONS: Validate absorbing-plane geometry and legacy declarations.
        void validateRun() const
        {
            if (steps() < 0 || restartStart() < 0 ||
                (restart() && restartStart() >= steps()))
                throw yaml_invalid_argument("Require steps >= 0 and 0 <= restart.start < steps.");
            // MODIFICATION: CONTINUOUS - Empty populations before the first
            // release are valid; bound the complete run's scheduled population.
            if (!(dt() > 0) || !std::isfinite(dt()))
                throw yaml_invalid_argument("Require finite dt > 0.");
            sourceSchedule().populationAt(steps()); // RETARDATION MODIFICATION: Validate retardation inputs before initializing CUDA or opening outputs.
            sourceRetardation(); // RETARDATION MODIFICATION: Validate retardation inputs before initializing CUDA or opening outputs.
            // MODIFICATION: CONTINUOUS - Future releases require their boxes
            // on restarts, while old initial-only restarts may still omit start.
            if (!restart() || timedSources() || hasSourceBoxes())
                sourceBoxes();
            if (restart() && config["simulation"]["restart"]["steps"])
                throw yaml_invalid_argument("Use simulation.steps for TOTAL duration; restart.steps is not supported.");
            // FIRST ARRIVAL MODIFICATIONS: Concentration summaries are disabled;
            // their former output.csv configuration is ignored in every mode.
            if (firstArrival() && (!std::isfinite(controlPlaneX()) || controlPlaneX() < 0 ||
                                   controlPlaneX() > static_cast<T>(nx()) * dx()))
                throw yaml_invalid_argument("Control-plane x must be finite and within the x extent of the domain.");
            if (firstArrival() && originalRunRestart())
                throw yaml_invalid_argument("Cannot restart a declared original run with first arrival enabled.");
            if (snapshotOutput())
            {
                if (snapshotUseSkip() && config["output"]["snapshot"]["steps"])
                    throw yaml_invalid_argument("Specify snapshot skip OR steps, not both.");
                if (snapshotUseSkip() && snapshotSkip() <= 0)
                    throw yaml_invalid_argument("Snapshot skip must be positive.");
                if (!snapshotUseSkip())
                {
                    int previous = -1;
                    for (int i = 0; i < snapshotSize(); ++i)
                    {
                        const int step = snapshotStep(i);
                        if (step < 0 || step <= previous)
                            throw yaml_invalid_argument("Snapshot steps must be nonnegative and strictly increasing.");
                        previous = step;
                    }
                }
                snapshotPath(steps());
            }
        }

        // OUTPUT PARAMETERS

        /**
        * @brief Check if output to CSV is required.
        */
        bool csvOutput() const
        {
            if (config["output"]["csv"])
                return true;
            return false;
        }

        /**
        * @brief CSV file path.
        */
        std::string csvPath() const
        {
            return config["output"]["csv"]["file"].as<std::string>();
        }

        /**
        * @brief Output every 'skip' steps.
        */
        int csvSkip() const
        {
            return config["output"]["csv"]["skip"].as<int>();
        }

        /**
        * @brief Number of items to export.
        */
        int csvNumberOfItems() const
        {
            return config["output"]["csv"]["items"].size();
        }

        /**
        * @brief Label of the output item.
        * @param i ID of the item
        */
        std::string csvItemLabel(int i) const
        {
            assert(i < csvNumberOfItems());
            return config["output"]["csv"]["items"][i]["label"].as<std::string>();
        }

        /**
        * @brief Label of the output item.
        * @param i ID of the item
        */
        std::string csvItemType(int i) const
        {
            assert(i < csvNumberOfItems());
            return config["output"]["csv"]["items"][i]["type"].as<std::string>();
        }

        /**
        * @brief Value x of the output item. Valid only if type=='after-x'.
        * @param i ID of the item
        */
        T csvItemX(int i) const
        {
            assert(!csvItemType(i).compare("after-x"));
            return config["output"]["csv"]["items"][i]["x"].as<T>();
        }

        /**
        * @brief Value p1x of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP1X(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p1"][0].as<T>();
        }

        /**
        * @brief Value p1y of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP1Y(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p1"][1].as<T>();
        }

        /**
        * @brief Value p1z of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP1Z(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p1"][2].as<T>();
        }

        /**
        * @brief Value p2x of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP2X(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p2"][0].as<T>();
        }

        /**
        * @brief Value p2y of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP2Y(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p2"][1].as<T>();
        }

        /**
        * @brief Value p2z of the output item. Valid only if type=='box'.
        * @param i ID of the item
        */
        T csvItemP2Z(int i) const
        {
            assert(!csvItemType(i).compare("box"));
            return config["output"]["csv"]["items"][i]["p2"][2].as<T>();
        }

        /**
        * @brief Check if snapshot output is required.
        */
        bool snapshotOutput() const
        {
            if (config["output"]["snapshot"])
                return true;
            return false;
        }

        /**
        * @brief Check if we are using skip or the explicit vector for snapshots.
        */
        bool snapshotUseSkip() const
        {
            if (config["output"]["snapshot"]["skip"])
                return true;
            return false;
        }

        /**
        * @brief Output snapshot every 'skip' steps.
        */
        int snapshotSkip() const
        {
            return config["output"]["snapshot"]["skip"].as<int>();
        }

        /**
        * @brief Number of snapshots to output.
        */
        int snapshotSize() const
        {
            return config["output"]["snapshot"]["steps"].size();
        }

        /**
        * @brief Step where a snapshot is taken.
        * @param i Position in the steps list
        */
        int snapshotStep(int i) const
        {
            assert(i < snapshotSize());
            return config["output"]["snapshot"]["steps"][i].as<int>();
        }

        /**
        * @brief Snapshot file path for the given step.
        * @param step Current step
        */
        std::string snapshotPath(int step) const
        {
            // RESTART MODIFICATION: Always save a final checkpoint, even with scheduled snapshots disabled.
            auto path = snapshotOutput()
                ? config["output"]["snapshot"]["file"].as<std::string>()
                : std::string("checkpoint-*.csv");
            const auto marker = path.find('*');
            if (marker == std::string::npos || path.find('*', marker + 1) != std::string::npos)
                throw yaml_invalid_argument("Snapshot file must contain exactly one '*' timestep placeholder.");
            path.replace(marker, 1, std::to_string(step));

            return path;
        }


    private:

        YAML::Node config;

    };
}

#endif //PAR2_PARAMETERS_H
