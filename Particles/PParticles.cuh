/**
* @file PParticles.cuh
* @brief Header file for PParticles class.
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

#ifndef PAR2_PPARTICLES_CUH
#define PAR2_PPARTICLES_CUH

#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include "../Geometry/CartesianGrid.cuh"
#include "../Geometry/FaceField.cuh"
#include "MoveParticle.cuh"
#include <curand_kernel.h>
// RESTART MODIFICATION: Supply portable integer types for checkpoint signatures.
#include <cstdint>
// MULTI-SOURCE MODIFICATION: Represent initial boxes and their particle counts.
#include <vector>
#include "../Geometry/Box.h"
// FIRST ARRIVAL MODIFICATIONS: Stream arrivals without retaining departed particles on the host.
#include <ostream> // RETARDATION MODIFICATION: Share the per-source retardation group definition.
#include "../Utilities/Retardation.h" // RETARDATION MODIFICATION: Share the per-source retardation group definition.

namespace par2
{
    /**
    * @class PParticles
    * @brief Class managing a cloud of particles. It provides functions
    *        to initialize and move the particles on device.
    * @tparam T Float number precision
    */
    template<typename T>
    class PParticles
    {
    public:

        /**
        * @brief Constructor.
        * @param _grid Grid where the velocity is defined
        * @param _datax Velocity vector (x-direction)
        * @param _datay Velocity vector (y-direction)
        * @param _dataz Velocity vector (z-direction)
        * @param _molecularDiffusion Effective molecular diffusion
        * @param _alphaL Longitudinal dispersivity
        * @param _alphaT Transverse dispersivity
        * @param _nParticles Total number of particles
        * @param _seed Seed for pseudo-random number generator
        * @param _useTrilinearCorrection True if trilinear correction is used
        */
        PParticles(const grid::Grid<T>& _grid,
                   const thrust::host_vector<T> &_datax,
                   const thrust::host_vector<T> &_datay,
                   const thrust::host_vector<T> &_dataz,
                   T _molecularDiffusion,
                   T _alphaL,
                   T _alphaT,
                   unsigned int _nParticles,
                   long int _seed = time(NULL),
                   bool _useTrilinearCorrection = true,
                   // FIRST ARRIVAL MODIFICATIONS: Enable the absorbing x-plane independently of RNG assignment.
                   bool _firstArrival = false, T _controlPlaneX = T(0));

        /**
        * @brief Number of particles in the system.
        * @return Number of particles
        */
        unsigned int size() const;

        // FIRST ARRIVAL MODIFICATIONS: Restore the global release counter so
        // compacted particle IDs are permanent and never reused by later sources.
        void restoreReleasedCount(std::uint64_t released);
        std::uint64_t releasedCount() const { return nextId; }
        void collectArrivals(int step, T dt, std::ostream& output);

        /**
        * @brief Initialize particles inside a box defined by
        *        two points p1 and p2. The particles are uniformly
        *        distributed inside the box.
        * @param p1x x-component of p1
        * @param p1y y-component of p1
        * @param p1z z-component of p1
        * @param p2x x-component of p2
        * @param p2y y-component of p2
        * @param p2z z-component of p2
        */
        void initializeBox(T p1x, T p1y, T p1z,
                              T p2x, T p2y, T p2z);

        // MULTI-SOURCE MODIFICATION: Initialize the requested number of particles
        // in each source, retaining contiguous particle IDs in input source order.
        void initializeBoxes(const std::vector<Box<T>>& boxes,
                             const std::vector<unsigned int>& counts);

        // MODIFICATION: CONTINUOUS - Append each step's new particles without
        // moving existing ones or resetting the shared stochastic generator states.
        void releaseParticles(const std::vector<Box<T>>& boxes,
                              const std::vector<unsigned int>& counts, // RETARDATION MODIFICATION: Append fixed factors with each release and enable factor-aware snapshot output.
                              const RetardationGroups<T>& groups = {}); // RETARDATION MODIFICATION: Append fixed factors with each release and enable factor-aware snapshot output.
        void enableRetardation(bool enabled) { retardationEnabled = enabled; } // RETARDATION MODIFICATION: Append fixed factors with each release and enable factor-aware snapshot output.

        // RESTART MODIFICATION: Load ordinary snapshots or save/restore an exact stochastic state.
        void importCSV(const std::string& path);
        // MODIFICATION: CONTINUOUS - Check scheduled-source identity during exact restarts.
        void saveCheckpoint(const std::string& path, int step, T dt,
                            std::uint64_t sourceSignature = 0) const;
        void loadCheckpoint(const std::string& path, int step, T dt,
                            std::uint64_t sourceSignature = 0,
                            // FIRST ARRIVAL MODIFICATIONS: Support explicitly declared pre-metadata ordinary runs.
                            bool legacy = false);

        /**
        * @brief Execute one step of the particle tracking method using
        *        a time step dt.
        * @param dt Time step
        */
        void move(T dt);

        /**
        * @brief Export all the particles in a csv file.
        *        WARNING: this function is computationally expensive
        *        and should be avoided if computation time is critical.
        * @param fileName Path to the csv file
        */
        // RESTART MODIFICATION: Only final snapshots request lossless decimal precision.
        void exportCSV(const std::string &fileName, bool fullPrecision = false) const;

        /**
        * @brief Compute the percentage of particles inside a box
        *        defined by two points p1 and p2.
        * @param p1x x-component of p1
        * @param p1y y-component of p1
        * @param p1z z-component of p1
        * @param p2x x-component of p2
        * @param p2y y-component of p2
        * @param p2z z-component of p2
        * @return Percentage of particles inside the box.
        */
        T concentrationBox(T p1x, T p1y, T p1z,
                           T p2x, T p2y, T p2z) const;

        /**
        * @brief Compute the percentage of particles that crossed
        *        a plane orthogonal to the x-axis (i.e., px > xplane).
        * @param xplane Location of the plane
        * @return Percentage of particles after the plane.
        */
        T concentrationAfterX(T xplane) const;

    private:

        // RESTART MODIFICATION: Fingerprint physics, grid, velocity, timestep, and CUDA environment.
        std::uint64_t checkpointSignature(T dt) const;

        // MODIFICATION: CONTINUOUS - Reuse the same box initializer for initial
        // particles and appended releases, preserving the old random draw order.
        void initializeBoxesAt(const std::vector<Box<T>>& boxes,
                               const std::vector<unsigned int>& counts, unsigned int offset);

        // Thrust functor for one step of particle tracking
        MoveParticle<T> moveParticle;
        // Grid and physical variables
        grid::Grid<T> grid;
        T molecularDiffusion;
        T alphaL;
        T alphaT;
        unsigned int nParticles;
        // FIRST ARRIVAL MODIFICATIONS: Keep identity independent from packed array positions.
        thrust::device_vector<std::uint64_t> particleIds; // RETARDATION MODIFICATION: Keep a fixed factor beside each packed particle and retain legacy output when unused.
        thrust::device_vector<T> particleRetardation; // RETARDATION MODIFICATION: Keep a fixed factor beside each packed particle and retain legacy output when unused.
        bool retardationEnabled = false; // RETARDATION MODIFICATION: Keep a fixed factor beside each packed particle and retain legacy output when unused.
        std::uint64_t nextId;
        bool firstArrival;
        T controlPlaneX;
        // Velocity field stored on device (facefield)
        thrust::device_vector<T> datax;
        thrust::device_vector<T> datay;
        thrust::device_vector<T> dataz;
        // Velocity field stored on device (cornerfield or cellfield)
        thrust::device_vector<T> cdatax;
        thrust::device_vector<T> cdatay;
        thrust::device_vector<T> cdataz;
        // Particle positions stored on device
        thrust::device_vector<T> cx;
        thrust::device_vector<T> cy;
        thrust::device_vector<T> cz;
        // Vector of curand states stored on device
        thrust::device_vector<curandState_t> states;
        // If true, use trilinear interpolation
        bool useTrilinearCorrection;
        // Max number of particles simulated in each kernel
        const int maxParticles = 65536;
    };

}

#include "PParticles.cu"

#endif //PAR2_PPARTICLES_CUH
