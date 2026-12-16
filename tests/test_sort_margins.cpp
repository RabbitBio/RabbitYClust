#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {
struct Update {
    uint64_t key, index, payload;
};

uint64_t key_for(unsigned i) {
    const uint64_t bucket = i < 1888 ? 1 : i < 2033 ? 126 : 255;
    return (bucket << 32) | i;
}
}  // namespace

int main() {
    // With 24-byte records and 4 workers, bucket 126 can write a complete
    // 64-record block ending at 2048. Its last 15 records then overlap
    // bucket 255's destination until the cleanup barrier. Cover partial
    // final blocks as well. Sampling and worker schedules vary by run.
    for (unsigned n : {2048u, 2047u, 2049u}) {
        std::vector<Update> updates(n);
        for (int trial = 0; trial < (n == 2048 ? 256 : 8); ++trial) {
            for (unsigned i = 0; i < n; ++i)
                updates[i] = {key_for(i), i, ~key_for(i)};
            std::rotate(updates.begin(), updates.end() - 24, updates.end());
            ips2ra::parallel::sort(updates.begin(), updates.end(),
                [](const Update& e) { return e.key; }, 4);
            // Sorted keys alone cannot detect repeated or dropped records.
            for (unsigned i = 0; i < n; ++i) {
                const auto& e = updates[i];
                if (e.key != key_for(i) || e.index != i || e.payload != ~key_for(i)) {
                    std::fprintf(stderr, "sort lost a record at %u of %u (trial %d)\n", i, n, trial);
                    return 1;
                }
            }
        }
    }
}
