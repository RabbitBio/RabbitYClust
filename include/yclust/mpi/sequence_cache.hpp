#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/dist_store.hpp"

#include <memory>

namespace yclust::mpi {

class CacheProfile;

// Read-only, bounded cache of V1 shard pages. A reader never retains a pointer
// into an evictable page. Only the caller owns decoded sequence storage.
class SequenceCache {
public:
    SequenceCache(const std::vector<DistSeqStore::DiskShard>& shards, uint64_t budget,
                  CacheProfile* profile = nullptr);
    ~SequenceCache();

    uint32_t length(uint64_t ordinal) const;
    uint32_t decode(uint64_t ordinal, char* dst) const;  // Returns the decoded length.
    struct Stats {
        uint64_t resident_pages = 0;
        uint64_t reads = 0;
        uint64_t bytes_read = 0;
    };
    Stats stats() const noexcept;  // After all OpenMP readers have joined.
    uint64_t capacity_bytes() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
