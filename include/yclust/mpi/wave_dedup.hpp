#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace yclust::mpi {

// Match dedup_align_tasks exactly, including the signed diagonal rounding,
// 16-bit bin and the 64-bit-ID mixing rule even when both IDs fit in 32 bits.
template<class IdT>
uint64_t wave_task_key(const AlignPairTaskT<IdT>& t) noexcept {
    const uint64_t lo = std::min(t.query_id, t.target_id);
    const uint64_t hi = std::max(t.query_id, t.target_id);
    const int32_t diag = t.query_id < t.target_id ? t.diag_hint : -t.diag_hint;
    const uint64_t bin = static_cast<uint16_t>((diag + 4) >> 3);
    const uint64_t pair = sizeof(IdT) == 4 ? (lo << 32) | hi : mix_seq_pair64(lo, hi);
    return simd::murmur3_fmix64(pair, bin * 0x9E3779B97F4A7C15ULL);
}

// Keep DP on the bucket owner. Only a repeated key needs its candidate
// tasks compared across ranks. The output mask indexes the original wave.
template<class IdT>
uint64_t select_wave_tasks(const MpiGrid& grid, const std::vector<AlignPairTaskT<IdT>>& tasks,
                           std::vector<uint8_t>& keep, int threads) {
    using Task = AlignPairTaskT<IdT>;
    const auto order = [](const Task& t) {
        return std::tie(t.query_id, t.target_id, t.diag_hint, t.band_width);
    };
    struct Entry { uint64_t key, index; };
    const auto sort_keys = [threads](std::vector<Entry>& v) {
        if (v.size() > 1)
            ips2ra::parallel::sort(v.begin(), v.end(), [](const Entry& e) { return e.key; }, threads);
    };

    std::vector<Entry> local(tasks.size());
    #pragma omp parallel for schedule(static) num_threads(threads) if(tasks.size() >= 16384)
    for (size_t i = 0; i < tasks.size(); ++i) local[i] = {wave_task_key(tasks[i]), i};
    sort_keys(local);
    keep.assign(tasks.size(), 1);
    size_t n = 0;
    for (auto entry : local) {
        if (!n || local[n-1].key != entry.key) {
            local[n++] = entry;
        } else {
            auto& best = local[n-1].index;
            if (std::make_pair(order(tasks[entry.index]), entry.index) <
                std::make_pair(order(tasks[best]), best)) std::swap(entry.index, best);
            keep[entry.index] = 0;
        }
    }
    local.resize(n);
    if (grid.size() == 1) return n;

    // Contiguous key ranges yield one ordered stream per destination.
    // Frame it once with (source rank, first local ordinal, count). Grid
    // routing preserves each stream, including on a ragged 2D grid.
    const auto owner = [&](uint64_t key) { return int(((key >> 32) * grid.size()) >> 32); };
    struct Slot { uint64_t ordinal; int rank; };
    const auto target = [](const Slot& s) { return s.rank; };
    std::vector<Slot> conflicts;
    uint64_t totals[3];
    {
        std::vector<uint64_t> bytes(grid.size()), payload;
        payload.reserve(n + 3 * size_t(grid.size()));
        for (size_t first = 0; first < n;) {
            const int r = owner(local[first].key);
            const size_t base = payload.size();
            payload.push_back(grid.rank());
            payload.push_back(first);
            payload.push_back(0);
            size_t end = first;
            do { payload.push_back(local[end++].key); } while (end < n && owner(local[end].key) == r);
            payload[base+2] = end - first;
            bytes[r] = (payload.size() - base) * sizeof(uint64_t);
            first = end;
        }
        std::vector<uint8_t> raw;
        grid.route_2d_variable_bytes(bytes, reinterpret_cast<const uint8_t*>(payload.data()), raw, threads);
        std::vector<uint64_t>().swap(payload);
        // The common two-rank case needs just an intersection of the
        // two sorted streams, with no second sort or unpacking buffer.
        struct Stream { size_t begin, end; Slot first; };
        std::vector<Stream> streams;
        const size_t words = raw.size() / sizeof(uint64_t);
        const auto read = [&](size_t pos) {
            uint64_t value;
            std::memcpy(&value, raw.data() + pos * sizeof(value), sizeof(value));
            return value;
        };
        bool invalid = raw.size() % sizeof(uint64_t) != 0;
        for (size_t i = 0; i < words;) {
            if (words - i < 3 || read(i) >= uint64_t(grid.size()) || read(i+2) > words - i - 3) {
                invalid = true;
                break;
            }
            const auto end = i + 3 + read(i+2);
            streams.push_back({i+3, end, {read(i+1), int(read(i))}});
            i = end;
        }
        const auto mark = [&](const Stream& s, size_t i) {
            conflicts.push_back({s.first.ordinal + (i - s.begin), s.first.rank});
        };
        uint64_t unique = words - streams.size() * 3;
        if (streams.size() == 2) {
            const auto& a = streams[0];
            const auto& b = streams[1];
            size_t i = a.begin, j = b.begin;
            while (i < a.end && j < b.end) {
                const auto x = read(i), y = read(j);
                if (x == y) {
                    mark(a, i);
                    mark(b, j);
                    --unique;
                }
                i += x <= y;
                j += y <= x;
            }
        } else if (streams.size() > 2) {
            std::vector<Entry> owned;
            owned.reserve(unique);
            for (const auto& s : streams)
                for (size_t i = s.begin; i < s.end; ++i) owned.push_back({read(i), i});
            std::vector<uint8_t>().swap(raw);
            sort_keys(owned);
            for (size_t i = 0; i < owned.size();) {
                size_t end = i + 1;
                while (end < owned.size() && owned[end].key == owned[i].key) ++end;
                unique -= end - i - 1;
                if (end > i + 1) {
                    for (size_t j = i; j < end; ++j) {
                        const auto idx = owned[j].index;
                        const auto after = std::upper_bound(streams.begin(), streams.end(), idx,
                            [](size_t x, const Stream& y) { return x < y.begin; });
                        mark(*std::prev(after), idx);
                    }
                }
                i = end;
            }
        }
        const uint64_t counts[] = {unique, conflicts.size(), invalid};
        grid.allreduce_sum_u64_array(counts, totals, 3);
        if (totals[2]) throw CollectiveValidationError("Invalid wave key stream");
    }
    if (!totals[1]) return totals[0];

    // Return only contested ordinals to sources, then compare the original
    // directed tasks at their key owner. Exact ties go to the lowest rank.
    std::vector<Slot> requests;
    grid.route_2d_pods(conflicts.data(), conflicts.size(), target, requests, threads);
    struct Candidate { Task task; Slot source; };
    std::vector<Candidate> send, received;
    send.reserve(requests.size());
    for (const auto& s : requests) send.push_back({tasks[local[s.ordinal].index], s});
    grid.route_2d_pods(send.data(), send.size(),
                       [&](const Candidate& x) { return owner(wave_task_key(x.task)); }, received, threads);
    std::sort(received.begin(), received.end(), [&](const Candidate& a, const Candidate& b) {
        return std::make_tuple(wave_task_key(a.task), order(a.task), a.source.rank) <
               std::make_tuple(wave_task_key(b.task), order(b.task), b.source.rank);
    });
    conflicts.clear();
    for (size_t i = 1; i < received.size(); ++i)
        if (wave_task_key(received[i-1].task) == wave_task_key(received[i].task))
            conflicts.push_back(received[i].source);
    grid.route_2d_pods(conflicts.data(), conflicts.size(), target, requests, threads);
    for (const auto& s : requests) keep[local[s.ordinal].index] = 0;
    return totals[0];
}

} // namespace yclust::mpi

#endif
