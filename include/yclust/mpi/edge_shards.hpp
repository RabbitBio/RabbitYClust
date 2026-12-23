#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/basin_shards.hpp"
#include "yclust/mpi/bucket_sync.hpp"
#include "yclust/mpi/component_shards.hpp"
#include "yclust/mpi/sketch_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <new>
#include <utility>
#include <vector>

namespace yclust::mpi {

struct BucketEdgeCommit {
    uint64_t local_count = 0, retained = 0;
    bool fallback = false;
    uint64_t budget_left = 0;
};

// The large single-band path commits ungapped edges before aligned ones.
// Only the former has a pre-sort duplicate removal step on the CPU.
enum class BucketCommitMode { CoordinatorPrefix, Ungapped, Aligned };

// A wave's endpoint ordinals can outlive the sequence prefetch window. Keep
// the existing cascade inverse's two-ID footprint, but store an entry offset
// instead of the sub-ID so both the sub-ID and the exact length are available.
// One input row contributes at most one entry to this partition.
template<class IdT>
class BucketEdgeIndex {
    using Entry = typename SketchShards<IdT>::Entry;
    const std::vector<Entry>& entries_;
    const std::vector<RangeSpan>& spans_;
    std::vector<std::pair<IdT, IdT>> slots_;

public:
    BucketEdgeIndex(const std::vector<Entry>& entries, const std::vector<RangeSpan>& spans)
        : entries_(entries), spans_(spans) {}

    void prepare(int threads) {
        if (!slots_.empty()) return;
        // Only live spans have restored real IDs. Shared pivots precede
        // the first slice and appear exactly once in the index.
        const auto first = [](const RangeSpan& s) {
            return s.offset == s.head_offset + s.head_count ? s.head_offset : s.offset;
        };
        size_t count = 0;
        for (const auto& s : spans_) count += s.offset + s.length - first(s);
        slots_.reserve(count);
        for (const auto& s : spans_) {
            for (size_t j = first(s); j < s.offset + s.length; ++j)
                slots_.emplace_back(entries_[j].real, static_cast<IdT>(j));
        }
        if (slots_.size() > 1)
            ips2ra::parallel::sort(slots_.begin(), slots_.end(),
                [](const auto& p) { return p.first; }, threads);
    }

    void release() { decltype(slots_)().swap(slots_); }

    const Entry* find(IdT real) const noexcept {
        const auto it = std::lower_bound(slots_.begin(), slots_.end(), real,
            [](const auto& p, IdT id) { return p.first < id; });
        return it != slots_.end() && it->first == real ? &entries_[it->second] : nullptr;
    }
};

// A complete collision bucket belongs to one worker, including the shared
// pivots of its slices. No other worker can produce this pair in this wave.
template<class IdT>
size_t dedup_bucket_edges(std::vector<VerifiedEdgeT<IdT>>& edges, int threads) {
    using Edge = VerifiedEdgeT<IdT>;
    for (auto& e : edges)
        if (e.v < e.u) std::swap(e.u, e.v);
    if (threads > 1 && edges.size() >= 16384) {
        if constexpr (sizeof(IdT) == 4) {
            ips2ra::parallel::sort(edges.begin(), edges.end(), [](const Edge& e) {
                return (uint64_t(e.u) << 32) | e.v;
            }, threads);
        } else {
            // Preserve all bits of both ordinals, even above 4B sequences.
            ips2ra::parallel::sort(edges.begin(), edges.end(),
                                   [](const Edge& e) { return e.u; }, threads);
            for (size_t i = 0, j; i < edges.size(); i = j) {
                j = i + 1;
                while (j < edges.size() && edges[j].u == edges[i].u) ++j;
                if (j > i + 1)
                    std::sort(edges.begin()+i, edges.begin()+j,
                              [](const Edge& a, const Edge& b) { return a.v < b.v; });
            }
        }
    } else {
        std::sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
            return a.u != b.u ? a.u < b.u : a.v < b.v;
        });
    }
    size_t count = 0, self = 0;
    IdT last_self = invalid_seq_id<IdT>();
    for (const auto& e : edges) {
        if (e.u == e.v) {
            self += e.u != last_self;
            last_self = e.u;
            continue;
        }
        if (count && edges[count-1].u == e.u && edges[count-1].v == e.v)
            edges[count-1].id_q15 = std::max(edges[count-1].id_q15, e.id_q15);
        else
            edges[count++] = e;
    }
    edges.resize(count);
    // The reference sort counts distinct self pairs before skipping them
    // at commit. They never occupy a slot in the actual inheritance budget.
    return count + self;
}

namespace edge_detail {

// Match the 16 delta bins in apply_deterministic_unions. The last bin
// includes every delta for which the 16-bit packed key saturates.
inline size_t delta_bin(uint32_t d) noexcept {
    if (d < 4) return d;
    if (d < 8) return 4 + (d-4)/2;
    if (d < 16) return 6 + (d-8)/4;
    if (d < 32) return 8 + (d-16)/8;
    if (d < 64) return 10 + (d-32)/16;
    if (d < 128) return 12 + (d-64)/32;
    return d < 256 ? 14 : 15;
}

template<class IdT>
bool delta(const BucketEdgeIndex<IdT>& index, const VerifiedEdgeT<IdT>& edge, uint32_t& value) noexcept {
    const auto* a = index.find(edge.u);
    const auto* b = index.find(edge.v);
    if (!a || !b) return false;
    value = a->length > b->length ? a->length - b->length : b->length - a->length;
    return true;
}

// The CPU chooses the sorting method from raw bin counts, before deduplication.
// Carry missing metadata in the last slot of the same reduction.
using RawBins = std::array<uint64_t, 17>;

template<class IdT>
RawBins raw_bins(const BucketEdgeIndex<IdT>& index, const std::vector<VerifiedEdgeT<IdT>>& edges, int threads) {
    RawBins result{};
    auto* bins = result.data();
    #pragma omp parallel for schedule(static) num_threads(threads) if(edges.size() >= 16384) reduction(+:bins[:17])
    for (size_t i = 0; i < edges.size(); ++i) {
        uint32_t d;
        ++bins[delta(index, edges[i], d) ? delta_bin(d) : 16];
    }
    return result;
}

} // namespace edge_detail

// Partition each rank's unique edges into retained and CC-only regions.
// A bounded histogram finds the global cutoff one radix digit at a time.
// Equal keys cannot cross ranks because both endpoints share a single
// collision bucket. Only the crossing wave needs this selection.
template<class IdT>
size_t partition_inherited_edges(const MpiGrid& grid, const BucketEdgeIndex<IdT>& index,
                                std::vector<VerifiedEdgeT<IdT>>& edges, uint64_t wanted,
                                const std::array<uint64_t,16>& sort_sizes, int threads) {
    if (!wanted) return 0;
    std::vector<uint32_t> delta(edges.size());
    int missing = 0;
    #pragma omp parallel for schedule(static) num_threads(threads) if(edges.size() >= 16384) reduction(|:missing)
    for (size_t i = 0; i < edges.size(); ++i)
        missing |= !edge_detail::delta(index, edges[i], delta[i]);

    // [0, first) is already selected. [first, last) contains the remaining
    // candidates matching the cutoff prefix. All ranks refine the same
    // prefix, even when their local candidate range is empty.
    size_t first = 0, last = edges.size();
    const auto exchange = [&](size_t a, size_t b) {
        std::swap(edges[a], edges[b]);
        std::swap(delta[a], delta[b]);
    };
    uint64_t prefix = 0;
    const auto select = [&](int bytes, auto field) {
        prefix = 0;
        for (int shift = (bytes-1)*8; shift >= 0; shift -= 8) {
            const auto digit = [&](size_t i) { return static_cast<uint8_t>(field(i) >> shift); };
            uint64_t local[257]{}, global[257];
            #pragma omp parallel for schedule(static) num_threads(threads) if(last-first >= 65536) reduction(+:local[:257])
            for (size_t i = first; i < last; ++i) ++local[digit(i)];
            // Check endpoint coverage without another synchronization.
            local[256] = missing;
            grid.allreduce_sum_u64_array(local, global, 257);
            if (global[256]) throw CollectiveValidationError("Missing bucket length at inherited edge cutoff");
            size_t pivot = 0;
            while (pivot < 256 && wanted > global[pivot]) wanted -= global[pivot++];
            if (pivot == 256) throw CollectiveValidationError("Invalid inherited edge prefix size");
            prefix = (prefix << 8) | pivot;
            if (local[pivot] != last-first) {
                size_t i = first;
                while (i < last) {
                    const auto d = digit(i);
                    if (d < pivot) exchange(first++, i++);
                    else if (d > pivot) exchange(i, --last);
                    else ++i;
                }
            }
            if (wanted == global[pivot]) return true;
        }
        return false;
    };

    // A short CPU sort orders by exact (delta, u, v). A long one first
    // sorts by (clipped delta, low32(u), low16(v)), then by the exact key.
    // Each clipped delta belongs to exactly one sort range in either case.
    const auto u = [&](size_t i) { return edges[i].u; };
    const auto v = [&](size_t i) { return edges[i].v; };
    if (select(2, [&](size_t i) { return std::min(delta[i], 65535u); })) return last;
    const uint32_t clipped = static_cast<uint32_t>(prefix);
    if (sort_sizes[edge_detail::delta_bin(clipped)] >= 16384 &&
        (select(4, u) || select(2, v))) return last;
    if (clipped == 65535u && select(4, [&](size_t i) { return delta[i]; })) return last;
    if (select(sizeof(IdT), u) || select(sizeof(IdT), v)) return last;
    throw CollectiveValidationError("Duplicate inherited edge on different bucket owners");
}

// All ranks enter, including those with no accepted edges. Only rank zero
// supplies the pass map and inheritance budget. CC consumes pass-local IDs,
// while inherited edges keep their original sequence IDs and best scores.
template<class IdT>
BucketEdgeCommit commit_bucket_edges(const MpiGrid& grid, ComponentShards<IdT>& cc,
                                     BasinShards<IdT>& basins, const SeqProvider& provider,
                                     const DistSeqStore& input, const std::vector<IdT>* active,
                                     std::vector<VerifiedEdgeT<IdT>>& edges, uint64_t remaining,
                                     int threads, BucketEdgeIndex<IdT>& index, bool large_pass,
                                     BucketCommitMode mode = BucketCommitMode::CoordinatorPrefix,
                                     CommitTiming* timing = nullptr) try {
    const uint64_t local[] = {edges.size(), !grid.rank() && active, grid.rank() ? 0 : remaining};
    uint64_t global[3];
    double wall = timing ? MPI_Wtime() : 0;
    const auto elapsed = [&] {
        const double now = MPI_Wtime();
        return now - std::exchange(wall, now);
    };
    grid.allreduce_sum_u64_array(local, global, 3);
    if (timing) timing->enter_s += elapsed();
    if (!global[0]) return {0, 0, false, global[2]};
    const bool subset = global[1] != 0;
    remaining = global[2];

    const bool possible_cut = remaining && global[0] > remaining;
    const bool coordinator = mode == BucketCommitMode::CoordinatorPrefix;
    // Full passes need no index outside the potential cutoff wave.
    if (!edges.empty() && (subset || (possible_cut && !coordinator))) index.prepare(threads);
    const bool binned = large_pass && !coordinator && possible_cut && global[0] >= 16777216ULL;
    edge_detail::RawBins bins{};
    if (binned) {
        bins = edge_detail::raw_bins(index, edges, threads);
        if (timing) timing->budget_s += elapsed();
    }

    // Keep raw inputs for the coordinator only on the legacy replay path.
    std::vector<VerifiedEdgeT<IdT>> scratch;
    const bool replay = possible_cut && coordinator;
    if (replay) scratch = edges;
    auto& normalized = replay ? scratch : edges;
    const size_t unique = dedup_bucket_edges(normalized, threads);
    if (timing) timing->dedup_s += elapsed();
    const uint64_t total = grid.allreduce_sum_u64(normalized.size());
    if (timing) timing->count_s += elapsed();
    if (replay && total > remaining) return {0, 0, true};
    double mpi = timing ? grid.metrics().mpi_seconds() : 0;
    const auto elapsed_mpi = [&] {
        const double now = grid.metrics().mpi_seconds();
        return now - std::exchange(mpi, now);
    };
    if (replay) edges = std::move(scratch);
    if (!total) return {0, 0, false, remaining};

    size_t keep = edges.size();
    if (remaining && total > remaining) {
        std::array<uint64_t,16> sort_sizes;
        if (binned) {
            edge_detail::RawBins totals;
            grid.allreduce_sum_u64_array(bins.data(), totals.data(), totals.size());
            if (totals.back()) throw CollectiveValidationError("Missing bucket length for inherited edge bin");
            std::copy_n(totals.begin(), sort_sizes.size(), sort_sizes.begin());
        } else sort_sizes.fill(mode == BucketCommitMode::Ungapped ? grid.allreduce_sum_u64(unique) : global[0]);
        keep = partition_inherited_edges(grid, index, edges, remaining, sort_sizes, threads);
    }
    if (timing) {
        timing->budget_s += elapsed();
        timing->budget_mpi_s += elapsed_mpi();
    }

    // Stripe the conceptual concatenation by window number. A worker sends
    // floor(local/windows) per window, plus one for its consecutive remainder
    // slots. The sum in any window is at most ceil(total/windows), even when
    // all edges originated on one worker. Consume local items contiguously.
    // P12 contracts the complete wave before any cross-worker union.
    // The old hook protocol requires a bounded global endpoint window.
    const uint64_t windows = cc.local_enabled() ? 1 : 1 + (total - 1) / BasinExecutor::window;
    const uint64_t start = windows > 1 ? grid.exscan_sum_u64(edges.size()) % windows : 0;
    const auto length = [&](IdT id) {
        return provider.length(active ? active->at(id) : id);
    };
    std::vector<OrderedEdge<IdT>> pairs;
    BucketEdgeCommit result;
    size_t first = 0;
    for (uint64_t w = 0; w < windows; ++w) {
        const size_t n = edges.size() / windows + ((w + windows - start) % windows < edges.size() % windows);
        const auto* slice = n ? edges.data() + first : nullptr;
        pairs.resize(n);
        int failed = 0;
        #pragma omp parallel for schedule(static) num_threads(threads) if(n >= 16384) reduction(|:failed)
        for (size_t i = 0; i < n; ++i) {
            const auto& e = slice[i];
            if (!subset) pairs[i] = {e.u, e.v};
            else {
                const auto* u = index.find(e.u);
                const auto* v = index.find(e.v);
                if (u && v) pairs[i] = {u->sub, v->sub};
                else failed = 1;
            }
        }
        if (subset && grid.allreduce_max_u64(failed))
            throw CollectiveValidationError("Missing active ID for a verified bucket edge");
        result.local_count += cc.connect_local(pairs, length, subset ? nullptr : &input);
        if (timing) {
            timing->connect_s += elapsed();
            timing->connect_mpi_s += elapsed_mpi();
        }
        if (remaining) {
            basins.retain_local(slice, first < keep ? std::min(n, keep-first) : 0, threads);
            if (timing) {
                timing->retain_s += elapsed();
                timing->retain_mpi_s += elapsed_mpi();
            }
        }
        first += n;
    }
    result.retained = std::min(remaining, total);
    result.budget_left = remaining - result.retained;
    return result;
} catch (const std::bad_alloc&) {
    std::fprintf(stderr, "[MPI] rank %d cannot allocate bucket edge scratch\n", grid.rank());
    MPI_Abort(grid.comm(), 1);
    throw;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
