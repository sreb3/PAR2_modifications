// FIRST ARRIVAL MODIFICATIONS: Preserve mode and population information beside
// every CSV so mode mismatches cannot be bypassed by approximate restart loading.
#ifndef PAR2_SNAPSHOT_METADATA_H
#define PAR2_SNAPSHOT_METADATA_H

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>

namespace par2
{
    struct SnapshotMetadata
    {
        bool firstArrival;
        double plane;
        int step;
        std::uint64_t released;
        std::uint64_t active; // RETARDATION MODIFICATION: Record group identity so CSV fallback cannot silently change particle assignments.
        std::uint64_t retardation; // RETARDATION MODIFICATION: Record group identity so CSV fallback cannot silently change particle assignments.

        // FIRST ARRIVAL MODIFICATIONS: Publish metadata only after a complete write.
        void write(const std::string& path) const
        {
            const auto temporary = path + ".tmp";
            try
            {
                std::ofstream out;
                out.exceptions(std::ios::failbit | std::ios::badbit);
                out.open(temporary);
                out << "PAR2_SNAPSHOT_METADATA 2\n" << std::setprecision(17) // RETARDATION MODIFICATION: Version metadata to preserve strict retardation compatibility.
                    << firstArrival << ' ' << plane << ' ' << step << ' '
                    << released << ' ' << active << ' ' << retardation << '\n'; // RETARDATION MODIFICATION: Publish the retardation signature beside each snapshot.
                out.close();
                if (std::rename(temporary.c_str(), path.c_str()) != 0)
                    throw std::runtime_error("Could not publish snapshot metadata");
            }
            catch (const std::exception& error)
            {
                std::remove(temporary.c_str());
                throw std::runtime_error("Could not save " + path + ": " + error.what());
            }
        }

        // FIRST ARRIVAL MODIFICATIONS: Distinguish absent metadata from malformed
        // metadata; malformed metadata is always an error, never a legacy assumption.
        static bool read(const std::string& path, SnapshotMetadata& result)
        {
            std::ifstream in(path);
            if (!in) return false;
            std::string magic;
            int version, mode;
            SnapshotMetadata value = {}; // RETARDATION MODIFICATION: Default legacy metadata to unretarded group identity.
            if (!(in >> magic >> version >> mode >> value.plane >> value.step >> value.released >> value.active) ||
                magic != "PAR2_SNAPSHOT_METADATA" || (version != 1 && version != 2) || (mode != 0 && mode != 1) || // RETARDATION MODIFICATION: Read both legacy and retardation-aware metadata versions.
                !std::isfinite(value.plane) || value.step < 0 || value.active > value.released ||
                value.released > static_cast<std::uint64_t>(std::numeric_limits<int>::max()) ||
                (version == 2 && !(in >> value.retardation)) || // RETARDATION MODIFICATION: Require the group signature in new metadata while accepting old files.
                !(in >> std::ws).eof()) // RETARDATION MODIFICATION: Require the group signature in new metadata while accepting old files.
                throw std::runtime_error("Invalid snapshot metadata: " + path);
            value.firstArrival = mode != 0;
            result = value;
            return true;
        }

        // FIRST ARRIVAL MODIFICATIONS: Hard compatibility checks happen before
        // checkpoint fallback and before any output from the continued run is opened.
        void validate(bool requestedMode, double requestedPlane, int requestedStep,
                      std::uint64_t expectedReleased, std::uint64_t requestedRetardation = 0) const // RETARDATION MODIFICATION: Check group compatibility before any approximate restart fallback.
        {
            if (firstArrival != requestedMode)
                throw std::runtime_error("Cannot restart: saved and requested 'first arrival' settings differ.");
            if (firstArrival && plane != requestedPlane)
                throw std::runtime_error("Cannot restart: the control-plane x value differs from the saved run.");
            if (retardation != requestedRetardation) // RETARDATION MODIFICATION: Reject added, removed, or changed retardation groups on continuation.
                throw std::runtime_error("Cannot restart: retardation groups differ from the saved run."); // RETARDATION MODIFICATION: Reject added, removed, or changed retardation groups on continuation.
            if (step != requestedStep || released != expectedReleased || active > released || // RETARDATION MODIFICATION: Reject added, removed, or changed retardation groups on continuation.
                (!firstArrival && active != released))
                throw std::runtime_error("Cannot restart: saved timestep/population does not match the source schedule.");
        }
    };
}

#endif
