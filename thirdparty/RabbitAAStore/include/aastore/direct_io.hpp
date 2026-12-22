#ifndef AASTORE_DIRECT_IO_HPP
#define AASTORE_DIRECT_IO_HPP

#include <cstdint>

namespace aastore::direct_io {

// YCLUST_AA_DIRECT=1 selects O_DIRECT for packed.bin for the life of
// this process. Indexes and optional name/description columns are unchanged.
bool enabled();

// Process-wide, cumulative monotonic counters. bytes includes alignment
// overreads but excludes padding beyond EOF. Times count unions of wall
// intervals, so concurrent reads and nested compute regions count once.
struct Stats {
    uint64_t bytes = 0;
    uint64_t calls = 0;
    uint64_t active_ns = 0;
    uint64_t overlap_ns = 0;
    uint64_t compute_ns = 0;
};

Stats snapshot();
void begin_compute();
void end_compute();

}  // namespace aastore::direct_io

#endif
