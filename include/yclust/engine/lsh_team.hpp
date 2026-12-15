#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <omp.h>

#if defined(__linux__)
#include <sys/syscall.h>
#include <unistd.h>
#endif

namespace yclust::detail {

inline constexpr unsigned kCacheStripeBits = 6;
inline constexpr int kCacheStripes = 1 << kCacheStripeBits;

// Avoid paying for a wide barrier at each short filter, sort and cache replay.
// Keep a worker per cache stripe and grow beyond that at about 16K active rows
// per worker. This is a scheduling grain, independent of bucket boundaries.
inline int lsh_team_size(int requested, uint64_t rows, bool eligible) {
    constexpr uint64_t grain = 1u << 14;
    if (!eligible || requested <= kCacheStripes || rows >= grain * requested)
        return requested;
    return std::max(kCacheStripes, static_cast<int>((rows + grain - 1) / grain));
}

// Observe the actual OpenMP team. With OMP_PROC_BIND, the initial thread's
// affinity alone can contain just one CPU even on a multi-node allocation.
inline bool spans_numa_nodes(int requested) {
#if defined(__linux__) && defined(SYS_getcpu)
    if (omp_in_parallel()) return false;
    unsigned low = std::numeric_limits<unsigned>::max(), high = 0;
    int valid = 1;
    #pragma omp parallel num_threads(requested) reduction(min:low) reduction(max:high) reduction(&:valid)
    {
        unsigned node = 0;
        if (::syscall(SYS_getcpu, nullptr, &node, nullptr) != 0 ||
            omp_get_num_threads() != requested) valid = 0;
        low = std::min(low, node);
        high = std::max(high, node);
    }
    return valid && low != high;
#else
    (void)requested;
    return false;
#endif
}

}  // namespace yclust::detail
