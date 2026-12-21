#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/pipeline_metrics.hpp"

#include <memory>

namespace yclust::mpi {

enum class SequencePath { Local, Shared, Replica, Batch, File, RmaMiss };

// Optional, fixed-size observation of the canonical sequence source. No MPI
// inside the readers. Only report() communicates, after the readers join.
class CacheProfile {
public:
    explicit CacheProfile(const PipelineMetrics& metrics);
    ~CacheProfile();
    void access(SequencePath path, bool decode, uint64_t ordinal, uint32_t length) noexcept;
    void page(bool index, size_t filled_bytes, bool opened) noexcept;
    void requests(uint64_t submitted, uint64_t distinct, uint64_t clipped) noexcept;
    void fetched(uint64_t records, uint64_t bytes) noexcept;
    void report(MPI_Comm comm, bool verbose) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace yclust::mpi

#endif
