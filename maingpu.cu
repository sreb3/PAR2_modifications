/**
* @file maingpu.cu
* @brief Entry point for PAR2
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
#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <exception>
// RESTART MODIFICATION: Detect stale-checkpoint removal failures and bound progress intervals.
#include <cerrno>
#include <cstdio>
#include <algorithm>
#include "Geometry/Point.cuh"
#include "Geometry/CartesianGrid.cuh"
#include "Geometry/FaceField.cuh"
#include "Geometry/CellField.cuh"
#include "Particles/PParticles.cuh"
#include "Utilities/Parameters.h"
// FIRST ARRIVAL MODIFICATIONS: Check mode and population metadata before restart fallback.
#include "Utilities/SnapshotMetadata.h"
#include "Utilities/spdlog/spdlog.h"

#include <thrust/host_vector.h>

namespace spd = spdlog;

void run(int argc, char** argv)
{
    auto console = spd::stdout_color_mt("console");
    console->set_pattern("%v");

    console->info("*********************************************************");
    console->info("*-------------------------------------------------------*");
    console->info("*------------------------- PAR2 ------------------------*");
    console->info("*-------------------------------------------------------*");
    console->info("*********************************************************");
    console->info("");

    std::string configurationFile;

    if (argc == 1)
    {
        console->info("Insert path to YAML configuration file:");
        std::cin >> configurationFile;
        console->info("");
    }
    else if (argc == 2)
    {
        configurationFile = std::string(argv[1]);
    }
    else
    {
        std::stringstream errorMessage;
        errorMessage << "Specify path to the YAML configuration file: "
                     << "(> par2 /path/to/configuration.yaml)";
        throw std::runtime_error(errorMessage.str());
    }

    std::string configurationPath =
        configurationFile.substr(0, configurationFile.find_last_of("/\\") + 1);

    auto logfile = spd::basic_logger_mt("logfile",
                configurationPath + std::string("par2.log"), true);

    logfile->info("Logfile created {}", configurationFile);

    // Start time
    auto t_start = std::chrono::system_clock::now();

    // Load configuration file
    par2::Parameters<PAR2_FLOAT> par(configurationFile);

    // RESTART MODIFICATION: Validate the absolute simulation range before creating output files.
    par.validateRun();
    const int startStep = par.restartStart();
    const int steps = par.steps();
    const PAR2_FLOAT dt = par.dt();
    const int remainingSteps = steps - startStep;
    // MODIFICATION: CONTINUOUS - Parse the three source inputs once; resumed
    // snapshots already include all releases through startStep.
    const auto sourceSchedule = par.sourceSchedule();
    const auto sourceBoxes = par.hasSourceBoxes() ? par.sourceBoxes() : std::vector<par2::Box<PAR2_FLOAT>>();
    const auto sourceSignature = par.sourceSignature(); // RETARDATION MODIFICATION: Parse fixed source compositions once and reuse them for every release.
    const auto retardationGroups = par.sourceRetardation(); // RETARDATION MODIFICATION: Parse fixed source compositions once and reuse them for every release.
    const auto retardationHash = par2::retardationSignature(retardationGroups); // RETARDATION MODIFICATION: Parse fixed source compositions once and reuse them for every release.
    // RESTART MODIFICATION: Resolve absolute or YAML-relative restart and output file paths.
    const auto resolvePath = [&configurationPath](const std::string& path) {
        const bool absolute = !path.empty() &&
            (path[0] == '/' || path[0] == '\\' || (path.size() > 1 && path[1] == ':'));
        return absolute ? path : configurationPath + path;
    };

    // FIRST ARRIVAL MODIFICATIONS: Validate modes before opening arrivals or
    // attempting a checkpoint/CSV fallback. Missing metadata requires an explicit
    // legacy ordinary-run declaration and can never enable first-arrival mode.
    par2::SnapshotMetadata restored = {false, 0, startStep, 0, 0};
    bool legacyRestart = false;
    if (par.restart())
    {
        const auto input = resolvePath(par.restartPath());
        const auto released = static_cast<std::uint64_t>(sourceSchedule.populationAt(startStep));
        if (!par2::SnapshotMetadata::read(input + ".meta", restored))
        {
            if (par.firstArrival() || !par.originalRunRestart())
                throw std::runtime_error("Restart snapshot has no mode metadata. Only an ordinary run may use "
                                         "'simulation.restart.original run: true' to declare a legacy input.");
            restored = {false, 0, startStep, released, released};
            legacyRestart = true;
        }
        restored.validate(par.firstArrival(), par.controlPlaneX(), startStep, released, retardationHash); // RETARDATION MODIFICATION: Reject group changes before loading positions or opening continued arrivals.
    }

    // Create grid
    auto grid = par2::grid::build<PAR2_FLOAT>(par.nx(), par.ny(), par.nz(),
                                         par.dx(), par.dy(), par.dz());
    logfile->info("Grid size: {} x {} x {}", par.nx(), par.ny(), par.nz());
    logfile->info("Cell size: {} x {} x {}", par.dx(), par.dy(), par.dz());

    // Create and load velocity field
    console->info("Import from MODFLOW...");
    thrust::host_vector<PAR2_FLOAT> datax, datay, dataz;
    par2::facefield::build<PAR2_FLOAT>(grid, datax, datay, dataz);

    if (par.velType() == "modflow")
    {
        par2::facefield::importFromModflow(grid, datax, datay, dataz,
                                          configurationPath + par.velPath(),
                                          par.rho());
        logfile->info("FTL file: {}", configurationPath + par.velPath());
        logfile->info("Porosity: {}", par.rho());
    }
    else
    {
        throw par2::yaml_invalid_argument("Velocity type must be 'modflow'.");
    }

    // Choose interpolation method
    bool cTrilinear = false;
    if (par.interp() == "trilinear")
    {
        cTrilinear = true;
    }
    else if (par.interp() == "finite difference")
    {
        cTrilinear = false;
    }
    else
    {
        throw par2::yaml_invalid_argument("Interpolation must be either 'trilinear' or 'finite difference'.");
    }
    logfile->info("Trilinear: {}", cTrilinear);

    // Create and initialize particles
    console->info("Device initialization...");
    long int seed = par.seed();
    logfile->info("Seed: {}", seed);
    logfile->info("Molecular diffusion: {}", par.Dm());
    logfile->info("Longitudinal dispersivity: {}", par.alphaL());
    logfile->info("Transverse dispersivity: {}", par.alphaT());
    // MODIFICATION: CONTINUOUS - Fresh runs begin empty and release at the start
    // of each active step. Restarts allocate only their saved population.
    // FIRST ARRIVAL MODIFICATIONS: Absorbed particles are absent from restored arrays.
    const unsigned int loadedParticles = par.restart() ? static_cast<unsigned int>(restored.active) : 0;
    logfile->info("Saved particles: {}; planned particles through final step: {}",
                  loadedParticles, sourceSchedule.populationAt(steps));
    par2::PParticles<PAR2_FLOAT> particles(grid, datax, datay, dataz,
                                     par.Dm(), par.alphaL(), par.alphaT(),
                                     // MODIFICATION: CONTINUOUS - Future releases grow this population.
                                     // FIRST ARRIVAL MODIFICATIONS: Apply absorbing movement only when enabled.
                                     loadedParticles, seed, cTrilinear, par.firstArrival(), par.controlPlaneX());
    particles.enableRetardation(!retardationGroups.empty()); // RETARDATION MODIFICATION: Configure factor-aware CSV loading and output before restoring particles.
    // FIRST ARRIVAL MODIFICATIONS: IDs of previously absorbed particles cannot be reused.
    if (par.restart()) particles.restoreReleasedCount(restored.released);

    // RESTART MODIFICATION: Prefer an exact checkpoint; ordinary CSV snapshots remain restartable.
    // A CSV-only restart uses a fresh random seed unless the user explicitly supplies one.
    if (par.restart())
    {
        const auto input = resolvePath(par.restartPath());
        logfile->info("Restart step: {}; total duration: {}", startStep, steps);
        console->info("Restarting from {}", input);
        try
        {
            // MODIFICATION: CONTINUOUS - Verify the same future source schedule on exact restoration.
            // FIRST ARRIVAL MODIFICATIONS: Metadata was checked outside this fallback handler.
            particles.loadCheckpoint(input + ".checkpoint", startStep, dt, sourceSignature, legacyRestart);
            console->info("Restored full-precision positions and random generator states.");
            logfile->info("Exact checkpoint loaded: {}", input + ".checkpoint");
        }
        catch (const std::runtime_error& error)
        {
            console->warn("{}; trying CSV positions. This restart will not reproduce the original random sequence.",
                          error.what());
            logfile->warn("Checkpoint unavailable/incompatible: {}; using CSV positions.", error.what());
            particles.importCSV(input);
        }
    }
    // MODIFICATION: CONTINUOUS - Log release geometry and rates without initializing
    // any particle twice; all injection happens at the start of the timestep loop.
    for (std::size_t i = 0; i < sourceBoxes.size(); ++i)
    {
        const auto& box = sourceBoxes[i];
        logfile->info("Source {}: {} particles per active step; P1: ({}, {}, {}); P2: ({}, {}, {})",
                      i + 1, sourceSchedule.rates[i], box.p1.x, box.p1.y, box.p1.z,
                      box.p2.x, box.p2.y, box.p2.z);
    }

    // FIRST ARRIVAL MODIFICATIONS: Concentration calculations and summary files
    // are disabled in every mode; particle snapshots remain independent.
    if (par.csvOutput())
        console->info("Concentration summary output is disabled; output.csv is ignored.");

    // FIRST ARRIVAL MODIFICATIONS: Every run creates a mode-marked arrivals file.
    // An ordinary run writes only its disabled marker; continued segments are separate.
    std::ofstream arrivals(resolvePath(par.arrivalsPath()));
    if (!arrivals) throw std::runtime_error("Could not open arrivals file " + resolvePath(par.arrivalsPath()));
    // FIRST ARRIVAL MODIFICATIONS: Write actual line boundaries so comment filtering
    // cannot consume arrival records or mistake the first particle for a CSV header.
    if (par.firstArrival())
        arrivals << "# first_arrival=true" << '\n' << "# control_plane_x="
                 << std::setprecision(std::numeric_limits<PAR2_FLOAT>::max_digits10) << par.controlPlaneX()
                 << '\n' << "# restart_step=" << startStep << '\n'
                 << "id,step,time,x coord,y coord,z coord" // RETARDATION MODIFICATION: Label the optional factor field in first-arrival records.
                 << (retardationGroups.empty() ? "" : ",retardation factor") << '\n'; // RETARDATION MODIFICATION: Label the optional factor field in first-arrival records.
    else
        arrivals << "# first_arrival=false" << '\n';
    arrivals.flush();
    if (!arrivals) throw std::runtime_error("Could not initialize arrivals file.");

    // Ready time
    auto t_ready = std::chrono::system_clock::now();

    // RESTART MODIFICATION: Track progress through only the remaining portion of the total duration.
    double completed = startStep;
    // RESTART MODIFICATION: Skip past absolute snapshot requests without shifting the schedule.
    int snapshotIndex = 0;
    if (par.snapshotOutput() && !par.snapshotUseSkip())
        while (snapshotIndex < par.snapshotSize() && par.snapshotStep(snapshotIndex) < startStep)
            ++snapshotIndex;

    console->info("");
    console->info("Start simulation...");
    // RESTART MODIFICATION: Output states at absolute timesteps, ending exactly at simulation.steps.
    for (int step = startStep; ; ++step)
    {
        // MODIFICATION: CONTINUOUS - Release before snapshots/output, then move
        // everyone forward. Restart input already contains this step's release.
        if (!(par.restart() && step == startStep))
        {
            const auto before = particles.size();
            particles.releaseParticles(sourceBoxes, sourceSchedule.countsAt(step), retardationGroups); // RETARDATION MODIFICATION: Repeat each active source composition without changing the global release schedule.
            if (particles.size() != before)
                logfile->info("Released {} particles at STEP {}; population {}",
                              particles.size() - before, step, particles.size());
        }
        // FIRST ARRIVAL MODIFICATIONS: Absorb newly detected crossings and
        // immediate arrivals from this step's releases before writing any snapshot.
        const auto activeBeforeAbsorption = particles.size();
        particles.collectArrivals(step, dt, arrivals);
        if (particles.size() != activeBeforeAbsorption)
            logfile->info("First arrivals at STEP {}: {}; active particles: {}",
                          step, activeBeforeAbsorption - particles.size(), particles.size());

        // RESTART MODIFICATION: Scheduled intermediate snapshots retain legacy CSV precision.
        // Lists and skip intervals refer to absolute steps, including after a restart.
        bool scheduled = false;
        if (par.snapshotOutput())
        {
            if (par.snapshotUseSkip())
                scheduled = step % par.snapshotSkip() == 0;
            else if (snapshotIndex < par.snapshotSize() && par.snapshotStep(snapshotIndex) == step)
            {
                scheduled = true;
                ++snapshotIndex;
            }
        }
        const bool finalStep = step == steps;
        if (finalStep || (scheduled && !(par.restart() && step == startStep)))
        {
            const auto output = resolvePath(par.snapshotPath(step));
            console->info("Writing Snapshot file {}", output);
            logfile->info("Writing Snapshot file {} (STEP {})", output, step);
            // RESTART MODIFICATION: Remove any old companion BEFORE replacing its CSV so an
            // interrupted write cannot pair this run with a different run's RNG state.
            const auto stale = output + ".checkpoint";
            if (std::remove(stale.c_str()) != 0 && errno != ENOENT)
                throw std::runtime_error("Could not remove stale checkpoint " + stale);
            // FIRST ARRIVAL MODIFICATIONS: Never leave old mode/population metadata
            // beside a replacement snapshot, including one interrupted during writing.
            const auto oldMetadata = output + ".meta";
            if (std::remove(oldMetadata.c_str()) != 0 && errno != ENOENT)
                throw std::runtime_error("Could not remove stale snapshot metadata " + oldMetadata);
            particles.exportCSV(output, finalStep);
            // RESTART MODIFICATION: Save matching positions and RNG states at the final boundary,
            // even when that timestep was not requested in the output schedule.
            if (finalStep)
            {
                // MODIFICATION: CONTINUOUS - Final state is after this step's release.
                particles.saveCheckpoint(output + ".checkpoint", step, dt, sourceSignature);
                console->info("Saved exact restart checkpoint {}", output + ".checkpoint");
            }
            // FIRST ARRIVAL MODIFICATIONS: Flush arrival records before publishing
            // a restartable snapshot's mode, released count, and active population.
            arrivals.flush();
            if (!arrivals) throw std::runtime_error("Could not flush arrival records.");
            const par2::SnapshotMetadata metadata = {
                par.firstArrival(), static_cast<double>(par.controlPlaneX()), step,
                particles.releasedCount(), particles.size(), retardationHash // RETARDATION MODIFICATION: Persist retardation identity in every snapshot, including intermediate outputs.
            };
            metadata.write(output + ".meta");
        }

        // RESTART MODIFICATION: Report restart-relative progress without dividing by zero.
        if (step >= completed || finalStep)
        {
            const double percent = remainingSteps == 0 ? 100.0 :
                100.0 * (step - startStep) / remainingSteps;
            console->info("{:3.0f}% completed (STEP {})", percent, step);
            completed += std::max(1.0, remainingSteps / 50.0);
        }
        // RESTART MODIFICATION: Never advance positions or RNG states past the final saved step.
        if (finalStep)
            break;
        particles.move(dt);
    }

    console->info("Simulation completed");
    console->info("");

    // FIRST ARRIVAL MODIFICATIONS: Check the final arrivals write and report
    // lifetime releases separately from the packed survivor count.
    arrivals.close();
    if (!arrivals) throw std::runtime_error("Could not finish arrivals file.");
    logfile->info("Released particles: {}; active particles: {}; absorbed particles: {}",
                  particles.releasedCount(), particles.size(), particles.releasedCount() - particles.size());

    // End time
    auto t_end = std::chrono::system_clock::now();

    // Print information about computation time
    std::chrono::duration<PAR2_FLOAT> preproc_seconds    = t_ready - t_start;
    std::chrono::duration<PAR2_FLOAT> simulation_seconds = t_end - t_ready;
    std::chrono::duration<PAR2_FLOAT> elapsed_seconds    = t_end - t_start;

    logfile->info("TIME PREPROCESSING: {}s", preproc_seconds.count());
    logfile->info("TIME SIMULATION: {}s", simulation_seconds.count());
    logfile->info("TIME ELAPSED: {}s", elapsed_seconds.count());

    console->info("TIME PREPROCESSING: {}s", preproc_seconds.count());
    console->info("TIME SIMULATION: {}s", simulation_seconds.count());
    console->info("TIME ELAPSED: {}s", elapsed_seconds.count());
}

int main(int argc, char** argv)
{
    int EXIT = EXIT_SUCCESS;

    try
    {
        run(argc, argv);
    }
    catch (const std::exception& e)
    {
        auto console = spdlog::get("console");
        if (console)
        {
            console->critical("Execution terminated with an error:");
            console->critical(e.what());
        }
        auto logfile = spdlog::get("logfile");
        if (logfile)
        {
            logfile->critical("Execution terminated with an error:");
            logfile->critical(e.what());
        }
        EXIT = EXIT_FAILURE;
    }
    // Release and close all loggers
    spd::drop_all();

    return EXIT;
}
