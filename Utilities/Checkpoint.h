// RESTART MODIFICATION: Versioned binary checkpoints preserve positions and every RNG byte.
// Raw RNG states require the same executable, CUDA toolchain, and GPU architecture.
#ifndef PAR2_CHECKPOINT_H
#define PAR2_CHECKPOINT_H

#include <cstdint> // RETARDATION MODIFICATION: Validate persistent particle retardation factors.
#include <cmath> // RETARDATION MODIFICATION: Validate persistent particle retardation factors.
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace par2
{
namespace checkpoint
{
    // RESTART MODIFICATION: Hash metadata and payload bytes to detect changed inputs or corruption.
    inline std::uint64_t hashBytes(std::uint64_t hash, const void* data, std::size_t size)
    {
        const unsigned char* bytes = static_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < size; ++i)
            hash = (hash ^ bytes[i]) * UINT64_C(1099511628211);
        return hash;
    }

    template<typename T>
    inline std::uint64_t hashValue(std::uint64_t hash, const T& value)
    {
        return hashBytes(hash, &value, sizeof(value));
    }

    template<typename T>
    inline std::uint64_t hashVector(std::uint64_t hash, const std::vector<T>& values)
    {
        return hashBytes(hash, values.data(), values.size() * sizeof(T));
    }

    // RESTART MODIFICATION: Publish a checkpoint only after its temporary file is fully written.
    template<typename T, typename State>
    void write(const std::string& path, int step, std::uint64_t signature,
               const std::vector<T>& x, const std::vector<T>& y,
               const std::vector<T>& z, const std::vector<State>& states,
               // FIRST ARRIVAL MODIFICATIONS: Version 2 also saves permanent IDs and the next unused ID.
               const std::vector<std::uint64_t>* ids = nullptr, std::uint64_t nextId = 0, // RETARDATION MODIFICATION: Version 3 optionally preserves fixed particle factors exactly.
               const std::vector<T>* factors = nullptr) // RETARDATION MODIFICATION: Version 3 optionally preserves fixed particle factors exactly.
    {
        if (x.size() != y.size() || x.size() != z.size() || step < 0)
            throw std::runtime_error("Invalid checkpoint dimensions");
        std::uint64_t checksum = UINT64_C(14695981039346656037);
        checksum = hashVector(checksum, x);
        checksum = hashVector(checksum, y);
        checksum = hashVector(checksum, z);
        checksum = hashVector(checksum, states);
        // FIRST ARRIVAL MODIFICATIONS: Include particle identity in the payload checksum.
        if (ids)
        {
            if (ids->size() != x.size()) throw std::runtime_error("Invalid checkpoint ID count");
            checksum = hashVector(checksum, *ids);
            checksum = hashValue(checksum, nextId);
        }
        if (factors) // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
        { // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
            if (!ids || factors->size() != x.size()) throw std::runtime_error("Invalid checkpoint factor count"); // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
            for (const T factor : *factors) // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
                if (!std::isfinite(factor) || factor < T(1)) throw std::runtime_error("Invalid checkpoint retardation factor"); // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
            checksum = hashVector(checksum, *factors); // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
        } // RETARDATION MODIFICATION: Include factors in checkpoint validation and corruption detection.
        // Header fields: magic, version, endian marker, element sizes, counts,
        // absolute timestep, model/toolchain signature, payload checksum.
        const std::uint64_t header[] = {
            // FIRST ARRIVAL MODIFICATIONS: Keep the original layout for callers without IDs.
            UINT64_C(0x5041523243484b50), factors ? 3u : (ids ? 2u : 1u), UINT64_C(0x0102030405060708), // RETARDATION MODIFICATION: Identify the version 3 factor payload while preserving older writer callers.
            sizeof(T), sizeof(State), x.size(), states.size(),
            static_cast<std::uint64_t>(step), signature, checksum
        };
        const std::string temporary = path + ".tmp";
        try
        {
            std::ofstream out;
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(temporary, std::ios::binary | std::ios::trunc);
            out.write(reinterpret_cast<const char*>(header), sizeof(header));
            out.write(reinterpret_cast<const char*>(x.data()), x.size() * sizeof(T));
            out.write(reinterpret_cast<const char*>(y.data()), y.size() * sizeof(T));
            out.write(reinterpret_cast<const char*>(z.data()), z.size() * sizeof(T));
            out.write(reinterpret_cast<const char*>(states.data()), states.size() * sizeof(State));
            // FIRST ARRIVAL MODIFICATIONS: Persist identity after the existing stochastic payload.
            if (ids)
            {
                out.write(reinterpret_cast<const char*>(ids->data()), ids->size() * sizeof(std::uint64_t));
                out.write(reinterpret_cast<const char*>(&nextId), sizeof(nextId));
            }
            if (factors) out.write(reinterpret_cast<const char*>(factors->data()), factors->size() * sizeof(T)); // RETARDATION MODIFICATION: Append factor bytes after the positions, RNG states, and permanent IDs.
            out.close(); // RETARDATION MODIFICATION: Append factor bytes after the positions, RNG states, and permanent IDs.
            if (std::rename(temporary.c_str(), path.c_str()) != 0)
                throw std::runtime_error("Could not publish checkpoint");
        }
        catch (const std::exception& error)
        {
            std::remove(temporary.c_str());
            throw std::runtime_error("Could not save " + path + ": " + error.what());
        }
    }

    // RESTART MODIFICATION: Validate all bytes before making a restored state visible to callers.
    template<typename T, typename State>
    void read(const std::string& path, int step, std::uint64_t signature,
              std::vector<T>& x, std::vector<T>& y,
              std::vector<T>& z, std::vector<State>& states,
              // FIRST ARRIVAL MODIFICATIONS: The expected released total comes from snapshot metadata.
              std::vector<std::uint64_t>* ids = nullptr, std::uint64_t expectedNextId = 0, // RETARDATION MODIFICATION: Allow factor-aware loading of new and legacy checkpoint versions.
              std::vector<T>* factors = nullptr) // RETARDATION MODIFICATION: Allow factor-aware loading of new and legacy checkpoint versions.
    {
        std::ifstream in(path, std::ios::binary);
        if (!in)
            throw std::runtime_error("Checkpoint is unavailable: " + path);
        std::uint64_t header[10] = {};
        in.read(reinterpret_cast<char*>(header), sizeof(header));
        if (!in || header[0] != UINT64_C(0x5041523243484b50) ||
            // FIRST ARRIVAL MODIFICATIONS: Accept legacy payloads or identity-aware version 2.
            (header[1] != 1 && !(ids && header[1] == 2) && !(ids && factors && header[1] == 3)) || header[2] != UINT64_C(0x0102030405060708) || // RETARDATION MODIFICATION: Accept version 3 only when the caller can receive particle factors.
            header[3] != sizeof(T) || header[4] != sizeof(State) ||
            header[5] != x.size() || header[6] != states.size() ||
            header[7] != static_cast<std::uint64_t>(step) || header[8] != signature)
            throw std::runtime_error("Checkpoint metadata is incompatible: " + path);

        std::vector<T> rx(x.size()), ry(x.size()), rz(x.size());
        std::vector<State> rs(states.size());
        in.read(reinterpret_cast<char*>(rx.data()), rx.size() * sizeof(T));
        in.read(reinterpret_cast<char*>(ry.data()), ry.size() * sizeof(T));
        in.read(reinterpret_cast<char*>(rz.data()), rz.size() * sizeof(T));
        in.read(reinterpret_cast<char*>(rs.data()), rs.size() * sizeof(State));
        // FIRST ARRIVAL MODIFICATIONS: Read identity before exposing restored values.
        std::vector<std::uint64_t> restoredIds;
        std::uint64_t nextId = 0;
        if (ids && header[1] >= 2) // RETARDATION MODIFICATION: Restore permanent IDs from both identity-aware checkpoint versions.
        {
            restoredIds.resize(x.size());
            in.read(reinterpret_cast<char*>(restoredIds.data()), restoredIds.size() * sizeof(std::uint64_t));
            in.read(reinterpret_cast<char*>(&nextId), sizeof(nextId));
        }
        std::vector<T> restoredFactors(x.size(), T(1)); // RETARDATION MODIFICATION: Read factors from new checkpoints and use R=1 for legacy files.
        if (header[1] == 3) // RETARDATION MODIFICATION: Read factors from new checkpoints and use R=1 for legacy files.
            in.read(reinterpret_cast<char*>(restoredFactors.data()), restoredFactors.size() * sizeof(T)); // RETARDATION MODIFICATION: Read factors from new checkpoints and use R=1 for legacy files.
        if (!in || in.peek() != std::char_traits<char>::eof()) // RETARDATION MODIFICATION: Read factors from new checkpoints and use R=1 for legacy files.
            throw std::runtime_error("Checkpoint is truncated or has extra data: " + path);
        std::uint64_t checksum = UINT64_C(14695981039346656037);
        checksum = hashVector(checksum, rx);
        checksum = hashVector(checksum, ry);
        checksum = hashVector(checksum, rz);
        checksum = hashVector(checksum, rs);
        // FIRST ARRIVAL MODIFICATIONS: Validate ordered, non-reused IDs and legacy compatibility.
        if (ids)
        {
            if (header[1] >= 2) // RETARDATION MODIFICATION: Validate the identity payload of version 2 and version 3 checkpoints.
            {
                checksum = hashVector(checksum, restoredIds);
                checksum = hashValue(checksum, nextId);
                if (nextId != expectedNextId) throw std::runtime_error("Checkpoint released total differs: " + path);
            }
            else
            {
                if (expectedNextId != x.size()) throw std::runtime_error("Legacy checkpoint cannot contain removed particles");
                restoredIds.resize(x.size());
                for (std::size_t i = 0; i < x.size(); ++i) restoredIds[i] = i;
            }
            for (std::size_t i = 0; i < restoredIds.size(); ++i)
                if (restoredIds[i] >= expectedNextId || (i && restoredIds[i] <= restoredIds[i - 1]))
                    throw std::runtime_error("Checkpoint has invalid particle IDs: " + path);
        }
        if (header[1] == 3) checksum = hashVector(checksum, restoredFactors); // RETARDATION MODIFICATION: Check every saved factor and its checksum before exposing restored data.
        for (const T factor : restoredFactors) // RETARDATION MODIFICATION: Check every saved factor and its checksum before exposing restored data.
            if (!std::isfinite(factor) || factor < T(1)) throw std::runtime_error("Invalid checkpoint retardation factor: " + path); // RETARDATION MODIFICATION: Check every saved factor and its checksum before exposing restored data.
        if (checksum != header[9]) // RETARDATION MODIFICATION: Check every saved factor and its checksum before exposing restored data.
            throw std::runtime_error("Checkpoint checksum failed: " + path);
        x.swap(rx);
        y.swap(ry);
        z.swap(rz);
        states.swap(rs);
        // FIRST ARRIVAL MODIFICATIONS: Install IDs only after the complete checkpoint validates.
        if (ids) ids->swap(restoredIds); // RETARDATION MODIFICATION: Install factors only after the complete checkpoint validates.
        if (factors) factors->swap(restoredFactors); // RETARDATION MODIFICATION: Install factors only after the complete checkpoint validates.
    }
}
}

#endif
