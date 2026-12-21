#pragma once

#include "ips2ra.hpp"

#include <array>
#include <chrono>
#include <cstddef>

namespace yclust {

// One coordinator timeline. No cross-rank clock subtraction or extra barriers.
// A round can visit these phases multiple times, once per radix partition.
struct LshRoundTiming {
    using Clock = std::chrono::steady_clock;
    enum Phase : size_t { Prepare, Sort, Buckets, Validate, Count };
    std::array<double, Count> seconds{};
    Phase phase = Prepare;
    Clock::time_point since{};

    void enter(Phase next, Clock::time_point now = Clock::now()) noexcept {
        seconds[phase] += std::chrono::duration<double>(now - since).count();
        phase = next;
        since = now;
    }
};

// In-place handoff from MinHash key production to equal-key run processing.
// Tie breaking, pruning and span construction belong to the consumer.
template<class Entries, class Key>
void sort_minhash_keys(Entries& entries, Key key, int threads, LshRoundTiming* timing) {
    if (timing) timing->enter(LshRoundTiming::Sort);
    if (entries.size() >= 2)
        ips2ra::parallel::sort(entries.begin(), entries.end(), key, threads);
    if (timing) timing->enter(LshRoundTiming::Buckets);
}

}  // namespace yclust
