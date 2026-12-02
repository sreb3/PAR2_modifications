/**
* @file PParticles.cu
* @brief Implementation file for PParticles class.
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

#include "../Geometry/FaceField.cuh"
#include "../Geometry/CornerField.cuh"

#include <thrust/execution_policy.h>
#include <thrust/count.h>
#include <thrust/fill.h>
#include <thrust/sort.h>
#include <fstream>
#include <algorithm>
// RESTART MODIFICATION: Support validated CSV imports, exact decimal output, and binary checkpoints.
#include <sstream>
#include <iomanip>
#include <limits>
#include <cmath>
#include "../Utilities/Checkpoint.h"
// FIRST ARRIVAL MODIFICATIONS: Assign permanent IDs and compact survivors without reordering them.
#include <thrust/sequence.h>
#include <thrust/partition.h>

namespace par2
{
    template<typename T>
    struct InitCURAND
    {
        unsigned long long seed;
        curandState_t *states;
        InitCURAND(unsigned long long _seed, thrust::device_vector<curandState_t> &_states)
        {
            seed = _seed;
            states = thrust::raw_pointer_cast(_states.data());
        }

        __device__
        void operator()(unsigned int i)
        {
            curand_init(seed, i, 0, &states[i]);
        }
    };

    template<typename T>
    struct InitVolume
    {
        curandState_t* states;
        T p1x, p1y, p1z;
        T p2x, p2y, p2z;
        InitVolume(thrust::device_vector<curandState_t> &_states,
                    T _p1x, T _p1y, T _p1z,
                    T _p2x, T _p2y, T _p2z)
        {
            states = thrust::raw_pointer_cast(_states.data());
            p1x = _p1x;
            p1y = _p1y;
            p1z = _p1z;
            p2x = _p2x;
            p2y = _p2y;
            p2z = _p2z;
        }

        using Position = thrust::tuple<T, T, T>;

        __device__
        Position operator()(unsigned int i) const
        {
            Position p;

            thrust::get<0>(p) = p1x + (p2x-p1x)*curand_uniform(&states[i]);
            thrust::get<1>(p) = p1y + (p2y-p1y)*curand_uniform(&states[i]);
            thrust::get<2>(p) = p1z + (p2z-p1z)*curand_uniform(&states[i]);

            return p;
        }
    };

    template<typename T>
    PParticles<T>::PParticles(const grid::Grid<T> &_grid,
                           const thrust::host_vector<T> &_datax,
                           const thrust::host_vector<T> &_datay,
                           const thrust::host_vector<T> &_dataz,
                           T _molecularDiffusion,
                           T _alphaL,
                           T _alphaT,
                           unsigned int _nParticles,
                           long int _seed,
                           bool _useTrilinearCorrection,
                           // FIRST ARRIVAL MODIFICATIONS: Carry absorbing-mode settings into movement.
                           bool _firstArrival, T _controlPlaneX)
            : nParticles(_nParticles), molecularDiffusion(_molecularDiffusion),
              alphaL(_alphaL), alphaT(_alphaT), grid(_grid), moveParticle(_grid),
              useTrilinearCorrection(_useTrilinearCorrection),
              // FIRST ARRIVAL MODIFICATIONS: Released count is independent of the active array size.
              nextId(_nParticles), firstArrival(_firstArrival), controlPlaneX(_controlPlaneX)
    {
        cx.resize(nParticles);
        cy.resize(nParticles);
        cz.resize(nParticles); // RETARDATION MODIFICATION: Default every particle to unretarded transport.
        particleRetardation.resize(nParticles, T(1)); // RETARDATION MODIFICATION: Default every particle to unretarded transport.

        // FIRST ARRIVAL MODIFICATIONS: Initial IDs are consecutive; restarts replace
        // them with the permanent IDs stored in their snapshot/checkpoint.
        particleIds.resize(nParticles);
        thrust::sequence(particleIds.begin(), particleIds.end(), std::uint64_t(0));
        moveParticle.firstArrival = firstArrival;
        moveParticle.controlPlaneX = controlPlaneX;

        datax = _datax;
        datay = _datay;
        dataz = _dataz;

        thrust::host_vector<T> _cdatax, _cdatay, _cdataz;
        if (useTrilinearCorrection)
        {
            par2::cornerfield::build(grid, _cdatax);
            par2::cornerfield::build(grid, _cdatay);
            par2::cornerfield::build(grid, _cdataz);

            par2::cornerfield::computeCornerVelocities(grid, _datax, _datay, _dataz,
                                                    _cdatax, _cdatay, _cdataz);
        }
        else
        {
            par2::cellfield::build(grid, _cdatax);
            par2::cellfield::build(grid, _cdatay);
            par2::cellfield::build(grid, _cdataz);

            par2::cellfield::computeDriftCorrection(grid, _datax, _datay, _dataz,
                                                    _cdatax, _cdatay, _cdataz,
                                                    molecularDiffusion, alphaL, alphaT);
        }
        cdatax = _cdatax;
        cdatay = _cdatay;
        cdataz = _cdataz;

        states.resize(maxParticles);
        thrust::counting_iterator<unsigned int> count(0);
        thrust::for_each(count, count+maxParticles, InitCURAND<T>(_seed, states));
        
        moveParticle.initialize(datax,
                                datay,
                                dataz,
                                cdatax,
                                cdatay,
                                cdataz,
                                molecularDiffusion,
                                alphaL,
                                alphaT,
                                states,
                                useTrilinearCorrection);

        cudaDeviceSynchronize();

    }

    template<typename T>
    unsigned int PParticles<T>::size() const
    {
        return nParticles;
    }

    // FIRST ARRIVAL MODIFICATIONS: Restore the total number ever released, including
    // those already absorbed, before validating IDs or injecting new particles.
    template<typename T>
    void PParticles<T>::restoreReleasedCount(std::uint64_t released)
    {
        if (released < nParticles || released > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
            throw std::invalid_argument("Invalid saved released-particle count.");
        nextId = released;
    }

    // FIRST ARRIVAL MODIFICATIONS: Predicates operate only on positions; permanent
    // IDs accompany coordinates during stable compaction, independently of RNG lanes.
    template<typename T>
    struct ArrivedAtPlane
    {
        T plane;
        __host__ __device__ bool operator()(T x) const { return x >= plane; }
    };

    template<typename T>
    struct BeforePlane
    {
        T plane;
        template<typename Tuple>
        __host__ __device__ bool operator()(const Tuple& particle) const
        {
            return thrust::get<0>(particle) < plane;
        }
    };

    // FIRST ARRIVAL MODIFICATIONS: Record each detected first arrival once, in
    // permanent-ID order, and retain only stable-packed survivors for future work.
    template<typename T>
    void PParticles<T>::collectArrivals(int step, T dt, std::ostream& output)
    {
        if (!firstArrival || nParticles == 0) return;
        const auto count = thrust::count_if(cx.begin(), cx.end(), ArrivedAtPlane<T>{controlPlaneX});
        if (count == 0) return;
        auto begin = thrust::make_zip_iterator(
            thrust::make_tuple(cx.begin(), cy.begin(), cz.begin(), particleIds.begin(), particleRetardation.begin())); // RETARDATION MODIFICATION: Compact particle factors together with their permanent IDs and coordinates.
        auto survivors = thrust::stable_partition(begin, begin + nParticles, BeforePlane<T>{controlPlaneX});
        const unsigned int remaining = static_cast<unsigned int>(survivors - begin);
        thrust::host_vector<T> hx(cx.begin() + remaining, cx.end());
        thrust::host_vector<T> hy(cy.begin() + remaining, cy.end());
        thrust::host_vector<T> hz(cz.begin() + remaining, cz.end());
        thrust::host_vector<std::uint64_t> ids(particleIds.begin() + remaining, particleIds.end());
        thrust::host_vector<T> factors(particleRetardation.begin() + remaining, particleRetardation.end()); // RETARDATION MODIFICATION: Copy only arriving factors for the arrival record.
        output << std::setprecision(std::numeric_limits<double>::max_digits10); // RETARDATION MODIFICATION: Copy only arriving factors for the arrival record.
        for (std::size_t i = 0; i < ids.size(); ++i) // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
        { // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
            output << ids[i] << ',' << step << ',' << static_cast<double>(step) * dt // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
                   << ',' << hx[i] << ',' << hy[i] << ',' << hz[i]; // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
            if (retardationEnabled) output << ',' << factors[i]; // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
            output << '\n'; // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
        } // RETARDATION MODIFICATION: Record a particle factor when retardation output is enabled.
        if (!output) throw std::runtime_error("Could not write the arrivals log.");
        cx.resize(remaining);
        cy.resize(remaining);
        cz.resize(remaining);
        particleIds.resize(remaining); // RETARDATION MODIFICATION: Remove arrived factors while preserving the survivor-factor association.
        particleRetardation.resize(remaining); // RETARDATION MODIFICATION: Remove arrived factors while preserving the survivor-factor association.
        nParticles = remaining;
    }

    template<typename T>
    void PParticles<T>::initializeBox(T p1x, T p1y, T p1z,
                                      T p2x, T p2y, T p2z)
    {
        thrust::counting_iterator<unsigned int> count(0);
        auto pBeg = thrust::make_zip_iterator(
            thrust::make_tuple(cx.begin(), cy.begin(), cz.begin()));

        auto functor = InitVolume<T>(states, p1x, p1y, p1z, p2x, p2y, p2z);

        for (auto i = 0; i*maxParticles < nParticles; i++)
        {
            unsigned int kernelSize = maxParticles;
            if (kernelSize > nParticles - i*maxParticles)
            {
                kernelSize = nParticles - i*maxParticles;
            }
            thrust::transform(count,
                              count + kernelSize,
                              pBeg + i*maxParticles,
                              functor);
        }
    }

    // MULTI-SOURCE MODIFICATION: Initialize explicit per-box counts while retaining
    // the existing 65,536-state RNG batching and single-box random sequence.
    template<typename T>
    void PParticles<T>::initializeBoxes(const std::vector<Box<T>>& boxes,
                                       const std::vector<unsigned int>& counts)
    // MODIFICATION: CONTINUOUS - Initial and continuous populations share range initialization.
    {
        initializeBoxesAt(boxes, counts, 0);
    }

    // MODIFICATION: CONTINUOUS - Grow only the position vectors; the fixed shared
    // RNG array and MoveParticle's pointers remain intact when particles are added.
    template<typename T>
    void PParticles<T>::releaseParticles(const std::vector<Box<T>>& boxes,
                                        const std::vector<unsigned int>& counts, // RETARDATION MODIFICATION: Accept a repeated retardation composition for each active source.
                                        const RetardationGroups<T>& groups) // RETARDATION MODIFICATION: Accept a repeated retardation composition for each active source.
    { // RETARDATION MODIFICATION: Accept a repeated retardation composition for each active source.
        unsigned int additional = 0;
        for (const auto count : counts)
        {
            // FIRST ARRIVAL MODIFICATIONS: Bound the lifetime ID space, not just survivors.
            if (count > static_cast<std::uint64_t>(std::numeric_limits<int>::max()) - nextId - additional)
                throw std::invalid_argument("Released population exceeds the supported integer range.");
            additional += count;
        }
        if (additional == 0) return;
        if (boxes.empty() || boxes.size() != counts.size())
            throw std::invalid_argument("Each particle release needs a matching source box.");
        for (const auto& box : boxes)
            if (!box.valid()) throw std::invalid_argument("Invalid release box.");
        if (!groups.empty()) // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
        { // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            std::vector<unsigned int> rates(counts.size()); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            for (std::size_t i = 0; i < groups.size(); ++i) // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            { // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                if (i >= rates.size()) throw std::invalid_argument("Retardation source count differs from release sources."); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                std::uint64_t total = 0; // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                for (const auto& group : groups[i]) total += group.count; // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                if (total > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                    throw std::invalid_argument("Retardation source count exceeds supported range."); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                rates[i] = static_cast<unsigned int>(total); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                if (counts[i] != 0 && counts[i] != rates[i]) // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
                    throw std::invalid_argument("Released counts do not match retardation groups."); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            } // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            validateRetardation(groups, rates); // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
            retardationEnabled = true; // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
        } // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
        const unsigned int offset = nParticles; // RETARDATION MODIFICATION: Validate active release sizes without requiring inactive sources to emit particles.
        cx.resize(nParticles + additional);
        cy.resize(nParticles + additional);
        cz.resize(nParticles + additional); // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        particleRetardation.resize(nParticles + additional, T(1)); // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        unsigned int factorOffset = offset; // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        for (std::size_t source = 0; source < counts.size(); ++source) // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        { // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
            if (counts[source] == 0) continue; // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
            if (!groups.empty()) // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                for (const auto& group : groups[source]) // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                { // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                    thrust::fill(particleRetardation.begin() + factorOffset, // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                                 particleRetardation.begin() + factorOffset + group.count, group.factor); // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                    factorOffset += group.count; // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
                } // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
            else factorOffset += counts[source]; // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        } // RETARDATION MODIFICATION: Assign contiguous group factors only to newly released particles; existing factors stay fixed.
        // FIRST ARRIVAL MODIFICATIONS: Append new permanent IDs without filling gaps from arrivals.
        particleIds.resize(nParticles + additional);
        thrust::sequence(particleIds.begin() + offset, particleIds.end(), nextId);
        nextId += additional;
        nParticles += additional;
        initializeBoxesAt(boxes, counts, offset);
    }

    // MODIFICATION: CONTINUOUS - Initialize only the suffix belonging to this
    // release; previous positions and particle IDs retain their values and order.
    template<typename T>
    void PParticles<T>::initializeBoxesAt(const std::vector<Box<T>>& boxes,
                                         const std::vector<unsigned int>& counts,
                                         unsigned int offset)
    {
        if (boxes.empty() || boxes.size() != counts.size() || offset > nParticles)
            throw std::invalid_argument("Each initial source box must have a particle count.");
        unsigned int total = 0;
        for (std::size_t i = 0; i < boxes.size(); ++i)
        {
            if (!boxes[i].valid() || counts[i] > nParticles - offset - total)
                throw std::invalid_argument("Invalid source box or particle count.");
            total += counts[i];
        }
        if (total != nParticles - offset)
            throw std::invalid_argument("Source particle counts must sum to the particle total.");

        thrust::counting_iterator<unsigned int> count(0);
        auto positions = thrust::make_zip_iterator(
            thrust::make_tuple(cx.begin(), cy.begin(), cz.begin()));
        for (std::size_t i = 0; i < boxes.size(); ++i)
        {
            const auto& box = boxes[i];
            auto functor = InitVolume<T>(states, box.p1.x, box.p1.y, box.p1.z,
                                                box.p2.x, box.p2.y, box.p2.z);
            for (unsigned int initialized = 0; initialized < counts[i]; )
            {
                const unsigned int size = std::min(
                    static_cast<unsigned int>(maxParticles), counts[i] - initialized);
                thrust::transform(count, count + size, positions + offset + initialized, functor);
                initialized += size;
            }
            offset += counts[i];
        }
    }

    // FIRST ARRIVAL MODIFICATIONS: Import sparse permanent IDs, sort by ID, and
    // validate against the saved active count and global released-particle counter.
    template<typename T>
    void PParticles<T>::importCSV(const std::string& path)
    {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Snapshot file not found: " + path);
        std::string line;
        if (!std::getline(in, line))
            throw std::runtime_error("Snapshot header is missing: " + path);
        const bool hasFactors = line == "id,x coord,y coord,z coord,retardation factor" || // RETARDATION MODIFICATION: Recognize optional factors and reject incomplete retarded CSV restarts.
                                line == "id,x coord,y coord,z coord,retardation factor\r"; // RETARDATION MODIFICATION: Recognize optional factors and reject incomplete retarded CSV restarts.
        if (retardationEnabled && !hasFactors) // RETARDATION MODIFICATION: Recognize optional factors and reject incomplete retarded CSV restarts.
            throw std::runtime_error("Restart with retardation groups requires a snapshot retardation factor column: " + path); // RETARDATION MODIFICATION: Recognize optional factors and reject incomplete retarded CSV restarts.
        struct Particle { std::uint64_t id; T x, y, z, factor = T(1); }; // RETARDATION MODIFICATION: Recognize optional factors and reject incomplete retarded CSV restarts.
        std::vector<Particle> rows;
        rows.reserve(nParticles);
        while (std::getline(in, line))
        {
            if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
            std::replace(line.begin(), line.end(), ',', ' ');
            std::istringstream row(line);
            Particle value;
            if (!(row >> value.id >> value.x >> value.y >> value.z) ||
                (hasFactors && !(row >> value.factor)) || // RETARDATION MODIFICATION: Validate saved factors and prevent retarded CSV data from becoming an ordinary run.
                !std::isfinite(value.factor) || value.factor < T(1) || // RETARDATION MODIFICATION: Validate saved factors and prevent retarded CSV data from becoming an ordinary run.
                (!retardationEnabled && value.factor != T(1)) || // RETARDATION MODIFICATION: Validate saved factors and prevent retarded CSV data from becoming an ordinary run.
                !(row >> std::ws).eof() || value.id >= nextId || // RETARDATION MODIFICATION: Validate saved factors and prevent retarded CSV data from becoming an ordinary run.
                !std::isfinite(value.x) || !std::isfinite(value.y) || !std::isfinite(value.z))
                throw std::runtime_error("Invalid snapshot row in " + path);
            rows.push_back(value);
            if (rows.size() > nParticles)
                throw std::runtime_error("Snapshot contains more active particles than its metadata: " + path);
        }
        if (in.bad() || rows.size() != nParticles)
            throw std::runtime_error("Snapshot active count does not match its metadata/source schedule: " + path);
        std::sort(rows.begin(), rows.end(), [](const Particle& a, const Particle& b) { return a.id < b.id; });
        thrust::host_vector<T> hx(nParticles), hy(nParticles), hz(nParticles), factors(nParticles); // RETARDATION MODIFICATION: Sort CSV factors together with their particle IDs.
        thrust::host_vector<std::uint64_t> ids(nParticles);
        for (std::size_t i = 0; i < rows.size(); ++i)
        {
            if (i && rows[i].id == rows[i - 1].id)
                throw std::runtime_error("Duplicate particle ID in " + path);
            hx[i] = rows[i].x; hy[i] = rows[i].y; hz[i] = rows[i].z; ids[i] = rows[i].id; // RETARDATION MODIFICATION: Retain each particle factor after sorting snapshot rows.
            factors[i] = rows[i].factor; // RETARDATION MODIFICATION: Retain each particle factor after sorting snapshot rows.
        }
        thrust::copy(hx.begin(), hx.end(), cx.begin());
        thrust::copy(hy.begin(), hy.end(), cy.begin());
        thrust::copy(hz.begin(), hz.end(), cz.begin());
        thrust::copy(ids.begin(), ids.end(), particleIds.begin()); // RETARDATION MODIFICATION: Restore the fixed factors even when RNG state is unavailable.
        thrust::copy(factors.begin(), factors.end(), particleRetardation.begin()); // RETARDATION MODIFICATION: Restore the fixed factors even when RNG state is unavailable.
    }

    // RESTART MODIFICATION: Refuse exact restoration when the numerical model or CUDA ABI changes.
    // Hash fields individually so structure padding cannot make signatures nondeterministic.
    template<typename T>
    std::uint64_t PParticles<T>::checkpointSignature(T dt) const
    {
        std::uint64_t hash = UINT64_C(14695981039346656037);
        const int dimensions[] = {grid.nx, grid.ny, grid.nz};
        const T values[] = {grid.dx, grid.dy, grid.dz, grid.px, grid.py, grid.pz,
                            molecularDiffusion, alphaL, alphaT, dt};
        // RESTART MODIFICATION: Use the version macro provided by the included CUDA runtime headers.
        const int toolchain[] = {CUDART_VERSION, __CUDACC_VER_MAJOR__, __CUDACC_VER_MINOR__};
        int device;
        cudaDeviceProp properties;
        if (cudaGetDevice(&device) != cudaSuccess ||
            cudaGetDeviceProperties(&properties, device) != cudaSuccess)
            throw std::runtime_error("Could not identify the checkpoint GPU architecture");
        hash = checkpoint::hashBytes(hash, dimensions, sizeof(dimensions));
        hash = checkpoint::hashBytes(hash, values, sizeof(values));
        hash = checkpoint::hashBytes(hash, toolchain, sizeof(toolchain));
        hash = checkpoint::hashValue(hash, properties.major);
        hash = checkpoint::hashValue(hash, properties.minor);
        hash = checkpoint::hashValue(hash, useTrilinearCorrection);
        for (const auto* field : {&datax, &datay, &dataz})
        {
            thrust::host_vector<T> host = *field;
            hash = checkpoint::hashBytes(hash, host.data(), host.size() * sizeof(T));
        }
        return hash;
    }

    // RESTART MODIFICATION: Save all 65,536 shared RNG states, including cached normal draws,
    // together with unrounded positions at the same boundary between timesteps.
    template<typename T>
    // MODIFICATION: CONTINUOUS - Preserve the current population and identify
    // its release schedule without changing the existing binary checkpoint layout.
    void PParticles<T>::saveCheckpoint(const std::string& path, int step, T dt,
                                      std::uint64_t sourceSignature) const
    {
        thrust::host_vector<T> hx = cx, hy = cy, hz = cz;
        thrust::host_vector<curandState_t> hs = states;
        auto signature = checkpointSignature(dt);
        if (sourceSignature != 0) signature = checkpoint::hashValue(signature, sourceSignature);
        // FIRST ARRIVAL MODIFICATIONS: Fingerprint the mode and persist sparse identity.
        signature = checkpoint::hashValue(signature, firstArrival);
        if (firstArrival) signature = checkpoint::hashValue(signature, controlPlaneX);
        thrust::host_vector<std::uint64_t> hostIds = particleIds;
        const std::vector<std::uint64_t> ids(hostIds.begin(), hostIds.end());
        const thrust::host_vector<T> hostFactors = particleRetardation; // RETARDATION MODIFICATION: Save exact factor bits alongside all other restart state.
        const std::vector<T> factors(hostFactors.begin(), hostFactors.end()); // RETARDATION MODIFICATION: Save exact factor bits alongside all other restart state.
        checkpoint::write(path, step, signature, // RETARDATION MODIFICATION: Save exact factor bits alongside all other restart state.
                          std::vector<T>(hx.begin(), hx.end()),
                          std::vector<T>(hy.begin(), hy.end()),
                          std::vector<T>(hz.begin(), hz.end()),
                          std::vector<curandState_t>(hs.begin(), hs.end()), &ids, nextId, &factors); // RETARDATION MODIFICATION: Write a version 3 checkpoint including per-particle factors.
    }

    // RESTART MODIFICATION: Copy into existing device storage to preserve the RNG pointers
    // already held by MoveParticle; install nothing until the full file validates.
    template<typename T>
    // MODIFICATION: CONTINUOUS - Expect the population released through the saved
    // step, and verify scheduled-source identity before restoring generator states.
    void PParticles<T>::loadCheckpoint(const std::string& path, int step, T dt,
                                      std::uint64_t sourceSignature,
                                      // FIRST ARRIVAL MODIFICATIONS: Old binaries are read only after an explicit declaration.
                                      bool legacy)
    {
        std::vector<T> hx(nParticles), hy(nParticles), hz(nParticles);
        std::vector<curandState_t> hs(states.size());
        auto signature = checkpointSignature(dt);
        if (sourceSignature != 0) signature = checkpoint::hashValue(signature, sourceSignature);
        // FIRST ARRIVAL MODIFICATIONS: New files bind RNG state to the same mode
        // and packed order; declared old ordinary files use the old signature.
        if (!legacy)
        {
            signature = checkpoint::hashValue(signature, firstArrival);
            if (firstArrival) signature = checkpoint::hashValue(signature, controlPlaneX);
        }
        std::vector<std::uint64_t> ids;
        std::vector<T> factors; // RETARDATION MODIFICATION: Load validated factors together with positions and generator states.
        checkpoint::read(path, step, signature, hx, hy, hz, hs, &ids, nextId, &factors); // RETARDATION MODIFICATION: Load validated factors together with positions and generator states.
        thrust::copy(hx.begin(), hx.end(), cx.begin());
        thrust::copy(hy.begin(), hy.end(), cy.begin());
        thrust::copy(hz.begin(), hz.end(), cz.begin());
        thrust::copy(hs.begin(), hs.end(), states.begin());
        thrust::copy(factors.begin(), factors.end(), particleRetardation.begin()); // RETARDATION MODIFICATION: Restore factor storage without changing RNG pointers or draw order.
        // FIRST ARRIVAL MODIFICATIONS: Restore IDs into existing storage after checksum validation.
        thrust::copy(ids.begin(), ids.end(), particleIds.begin());
    }

    template<typename T>
    void PParticles<T>::move(T dt)
    {
        thrust::counting_iterator<unsigned int> count(0);
        moveParticle.setTimeStep(dt);

        for (auto i = 0; i*maxParticles < nParticles; i++)
        {
            unsigned int kernelSize = maxParticles;
            if (kernelSize > nParticles - i*maxParticles)
            {
                kernelSize = nParticles - i*maxParticles;
            }

            auto pBeg = thrust::make_zip_iterator(
                thrust::make_tuple(cx.begin() + i*maxParticles,
                                   cy.begin() + i*maxParticles,
                                   cz.begin() + i*maxParticles,
                                   count, // RETARDATION MODIFICATION: Read particle factors in the same parallel movement kernel without additional random draws.
                                   particleRetardation.begin() + i*maxParticles)); // RETARDATION MODIFICATION: Read particle factors in the same parallel movement kernel without additional random draws.
            //auto pEnd = thrust::make_zip_iterator(
            //    thrust::make_tuple(cx.end(),   cy.end()  , cz.end()  , count+kernelSize));

            thrust::transform(pBeg, pBeg + kernelSize, pBeg, moveParticle);
        }
        cudaDeviceSynchronize();

    }

    // RESTART MODIFICATION: Preserve legacy intermediate output and optionally round-trip final positions.
    template<typename T>
    void PParticles<T>::exportCSV(const std::string &fileName, bool fullPrecision) const
    {
        // Copy to host memory
        thrust::host_vector<T> hx = cx;
        thrust::host_vector<T> hy = cy;
        thrust::host_vector<T> hz = cz;

        // FIRST ARRIVAL MODIFICATIONS: Snapshot identity is independent of row position.
        thrust::host_vector<std::uint64_t> ids = particleIds; // RETARDATION MODIFICATION: Copy factors only for snapshots that expose retardation.
        thrust::host_vector<T> factors; // RETARDATION MODIFICATION: Copy factors only for snapshots that expose retardation.
        if (retardationEnabled) factors = particleRetardation; // RETARDATION MODIFICATION: Copy factors only for snapshots that expose retardation.

        std::ofstream outStream;
        outStream.open(fileName);
        // RESTART MODIFICATION: max_digits10 retains every stored floating-point bit when read back.
        if (fullPrecision)
            outStream << std::setprecision(std::numeric_limits<T>::max_digits10);
        if (outStream.is_open())
        {
            outStream << "id,x coord,y coord,z coord"; // RETARDATION MODIFICATION: Add a factor column only when retardation groups were requested.
            if (retardationEnabled) outStream << ",retardation factor"; // RETARDATION MODIFICATION: Add a factor column only when retardation groups were requested.
            outStream << std::endl; // RETARDATION MODIFICATION: Add a factor column only when retardation groups were requested.
            for (unsigned int i = 0; i < nParticles; i++)
            {
                // FIRST ARRIVAL MODIFICATIONS: Keep sorted permanent IDs, allowing gaps after absorption.
                outStream << ids[i] << "," << hx[i] << "," << hy[i] << "," << hz[i]; // RETARDATION MODIFICATION: Preserve factor precision even when intermediate coordinates retain legacy rounding.
                if (retardationEnabled) // RETARDATION MODIFICATION: Preserve factor precision even when intermediate coordinates retain legacy rounding.
                    outStream << ',' << std::setprecision(std::numeric_limits<T>::max_digits10) << factors[i] // RETARDATION MODIFICATION: Preserve factor precision even when intermediate coordinates retain legacy rounding.
                              << std::setprecision(fullPrecision ? std::numeric_limits<T>::max_digits10 : 6); // RETARDATION MODIFICATION: Preserve factor precision even when intermediate coordinates retain legacy rounding.
                outStream << std::endl; // RETARDATION MODIFICATION: Preserve factor precision even when intermediate coordinates retain legacy rounding.
            }
        }
        else
        {
            throw std::runtime_error(std::string("Could not open file ") + fileName);
        }
        // RESTART MODIFICATION: Report disk/write errors instead of accepting a partial snapshot.
        outStream.close();
        if (!outStream)
            throw std::runtime_error("Could not finish writing snapshot " + fileName);
    }

    template<typename T>
    struct isInside
    {
        T plane;

        T p1x, p1y, p1z;
        T p2x, p2y, p2z;
        isInside(T _p1x, T _p1y, T _p1z,
                 T _p2x, T _p2y, T _p2z)
        {
            p1x = _p1x;
            p1y = _p1y;
            p1z = _p1z;
            p2x = _p2x;
            p2y = _p2y;
            p2z = _p2z;
        }

        using Position = thrust::tuple<T, T, T>;

        __device__
        bool operator()(Position p) const
        {
            return (p1x <= thrust::get<0>(p) && thrust::get<0>(p) <= p2x) &&
                   (p1y <= thrust::get<1>(p) && thrust::get<1>(p) <= p2y) &&
                   (p1z <= thrust::get<2>(p) && thrust::get<2>(p) <= p2z);
        }
    };

    template<typename T>
    T PParticles<T>::concentrationBox(T p1x, T p1y, T p1z,
                                      T p2x, T p2y, T p2z) const
    {
        // MODIFICATION: CONTINUOUS - No particles may exist before a delayed release.
        if (nParticles == 0) return T(0);
        auto pBeg = thrust::make_zip_iterator(
            thrust::make_tuple(cx.begin(), cy.begin(), cz.begin()));
        auto pEnd = thrust::make_zip_iterator(
            thrust::make_tuple(cx.end(),   cy.end()  , cz.end()  ));

        return thrust::count_if(pBeg, pEnd,
                    isInside<T>(p1x, p1y, p1z, p2x, p2y, p2z))/T(nParticles);
    }

    template<typename T>
    struct isAfter
    {
        T plane;

        isAfter(T _plane) : plane(_plane) {};

        __device__
        bool operator()(T x)
        {
            return x > plane;
        }
    };

    template<typename T>
    T PParticles<T>::concentrationAfterX(T xplane) const
    {
        // MODIFICATION: CONTINUOUS - Normalize by particles released so far, with zero before injection.
        if (nParticles == 0) return T(0);
        return thrust::count_if(cx.begin(), cx.end(),
                    isAfter<T>(xplane))/T(nParticles);
    }

}
