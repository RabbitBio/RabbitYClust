#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/engine/bucket_executor.hpp"
#include "yclust/engine/bucket_slices.hpp"
#include "yclust/mpi/bucket_wave.hpp"
#include "yclust/mpi/neg_shards.hpp"
#include "yclust/mpi/node_dp.hpp"
#include "yclust/mpi/sketch_shards.hpp"

#include <omp.h>
#include <climits>
#include <exception>
#include <numeric>
#include <optional>
#include <type_traits>

namespace yclust::mpi {

// Sketch owners route disjoint contiguous ranges of the 48-bit key space.
// A rank never materializes a remote bucket. Only the global logical position
// of each validation span is needed to reproduce the CPU's wave schedule.
template<class IdT>
class BucketShards {
    using Entry = typename SketchShards<IdT>::Entry;
    using Task = AlignPairTaskT<IdT>;
    using Edge = VerifiedEdgeT<IdT>;
    using Update = DeferredNegCacheUpdateT<IdT>;
    static constexpr auto limit = yclust::detail::max_unsplit_bucket;
    const MpiGrid& grid_;
    const SeqProvider& provider_;
    const OrdinalSource& source_;
    const ParentShards<IdT>& parents_;
    ComponentShards<IdT>& components_;
    BasinShards<IdT>& basins_;
    int threads_;
    float target_similarity_;
    BucketPlan plan_{};
    const std::vector<IdT>* active_ = nullptr;
    bool subset_ = false;
    bool aligned_labels_ = false, carried_labels_ = false;
    bool has_parent_active_ = false;
    std::vector<IdT> parent_active_;
    SketchShards<IdT> sketch_;
    NegShards<IdT> cache_;
    WaveCache wave_cache_;
    enum class CacheMode { Unknown, Disabled, Distributed, LayoutSensitive };
    CacheMode cache_mode_ = CacheMode::Unknown;
    std::vector<Entry> entries_;
    std::vector<RangeSpan> spans_;
    // Waves in a partition share the same immutable ordinal map.
    BucketEdgeIndex<IdT> index_{entries_, spans_};
    std::vector<uint64_t> ordinals_;
    std::vector<EdgeValidatorWorkspaceT<IdT>> work_;
    double initial_time_ = 0;
    uint32_t round_ = 0, part_ = 0;
    double partition_s_ = 0, partition_mpi_s_ = 0;

    // The sorted entries stay in place. Compact only the labels and span
    // descriptors, so no worker ever overwrites another worker's input.
    struct RunBlock {
        std::vector<RangeSpan> runs, slices;
        size_t label_start = 0, span_start = 0;
        BucketCounts counts{};
        bool oversized = false;
    };
    std::vector<RunBlock> blocks_;
    std::vector<IdT> labels_;
    std::vector<uint32_t> lengths_;
    struct WaveBuffer {
        std::vector<BucketItemT<IdT>> items;
        std::vector<RangeSpan> ranges;
        std::vector<uint32_t> order;
    } wave_buffer_;

    // Store only two transport windows, never a second wave. A span owns
    // its original row range in each array. Dense labels are private to
    // validation; CC still receives the untouched input labels in WaveBuffer.
    struct PreparedWindow {
        struct Counts { uint32_t items, groups; };
        std::vector<Counts> counts;
        std::vector<BucketItemT<IdT>> reps;
        std::vector<IdT> roots;
        std::vector<uint8_t> selected;
        size_t first = 0;

        bool restore(size_t span, size_t offset, EdgeValidatorWorkspaceT<IdT>& ws) const {
            const auto n = counts[span];
            if (!n.items) return false;
            const auto i = offset - first;
            ws.dedup_items.assign(reps.data() + i, reps.data() + i + n.items);
            ws.group_orig_root.assign(roots.data() + i, roots.data() + i + n.groups);
            return true;
        }
    };

    uint64_t prepare_window(const AnchorEdgeValidatorT<IdT>& validator, const WaveBuffer& data,
                            size_t start, size_t end, PreparedWindow& dst, EdgeValidationStats& local) {
        const auto& last = data.ranges[end - 1];
        dst.first = data.ranges[start].offset;
        const size_t n = last.offset + last.length - dst.first;
        dst.counts.resize(end - start);
        dst.reps.resize(n);
        dst.roots.resize(n);
        dst.selected.resize(n);
        std::exception_ptr failure;
        uint64_t total = 0;
        #pragma omp parallel num_threads(threads_) if(n >= 4096) reduction(+:total)
        {
            auto& ws = work_[omp_get_thread_num()];
            EdgeValidationStats stats{};
            #pragma omp for schedule(dynamic, 64)
            for (size_t i = start; i < end; ++i) {
                try {
                    const auto s = data.ranges[i];
                    const size_t pos = s.offset - dst.first;
                    const bool keep = validator.prepare_representatives(
                        data.items.data() + s.offset, s.length, ws, stats);
                    const uint32_t m = keep ? static_cast<uint32_t>(ws.dedup_items.size()) : 0;
                    const uint32_t g = keep ? static_cast<uint32_t>(ws.group_orig_root.size()) : 0;
                    dst.counts[i - start] = {m, g};
                    if (keep) {
                        std::copy_n(ws.dedup_items.data(), m, dst.reps.data() + pos);
                        std::copy_n(ws.group_orig_root.data(), g, dst.roots.data() + pos);
                    }
                    std::fill_n(dst.selected.data() + pos, m, 1);
                    std::fill_n(dst.selected.data() + pos + m, s.length - m, 0);
                    total += m;
                } catch (...) {
                    #pragma omp critical(yclust_bucket_prepare_failure)
                    { if (!failure) failure = std::current_exception(); }
                }
            }
            #pragma omp critical(yclust_bucket_prepare_stats)
            local += stats;
        }
        if (failure) std::rethrow_exception(failure);
        return total;
    }

    // Allocation inside an OpenMP loop must not throw across the team
    // boundary. The MPI main thread handles failure in partition().
    template<class Fn>
    void for_blocks(Fn fn) {
        std::exception_ptr failure;
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads_)
        for (size_t i = 0; i < blocks_.size(); ++i) {
            try {
                fn(i, blocks_[i]);
            } catch (...) {
                #pragma omp critical(yclust_bucket_block_failure)
                { if (!failure) failure = std::current_exception(); }
            }
        }
        if (failure) std::rethrow_exception(failure);
    }

    size_t spare_spans() const noexcept {
        return source_.static_buckets() && StaticBuckets::eligible(plan_.profile.similarity)
            ? StaticBuckets::spare_spans : 0;
    }

    // Range ownership makes (descending length, increasing rank, local
    // offset) identical to the CPU's (descending length, absolute offset).
    // Use prefix sums of span counts, including head-expanded super buckets.
    // Only distinct lengths above 4096 need a sparse histogram.
    uint64_t number_spans(const std::vector<uint32_t>& lengths, uint32_t largest) {
        std::vector<uint32_t> sizes;
        if (largest > limit) {
            for (auto n : lengths) if (n > limit) sizes.push_back(n);
            std::sort(sizes.begin(), sizes.end());
            sizes.erase(std::unique(sizes.begin(), sizes.end()), sizes.end());
            const uint64_t total = grid_.allreduce_sum_u64(sizes.size());
            if (total > INT_MAX) throw CollectiveValidationError("Too many distinct super bucket lengths");
            std::vector<int> counts(grid_.size()), offsets(grid_.size());
            int count = static_cast<int>(sizes.size());
            MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, grid_.comm());
            std::exclusive_scan(counts.begin(), counts.end(), offsets.begin(), 0);
            std::vector<uint32_t> all(total);
            MPI_Allgatherv(sizes.data(), count, MPI_UINT32_T, all.data(), counts.data(),
                           offsets.data(), MPI_UINT32_T, grid_.comm());
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            sizes.swap(all);
        }
        const auto bin = [&](uint32_t n) -> size_t {
            if (n <= limit) return n;
            return limit + 1 + (std::lower_bound(sizes.begin(), sizes.end(), n) - sizes.begin());
        };
        const size_t bins = std::min(largest, limit) + 1 + sizes.size();
        std::vector<uint64_t> mine(bins), totals(bins), next(bins);
        for (auto n : lengths) ++mine[bin(n)];
        grid_.allreduce_sum_u64_array(mine.data(), totals.data(), bins);
        MPI_Exscan(mine.data(), next.data(), static_cast<int>(bins), MPI_UINT64_T, MPI_SUM, grid_.comm());
        if (!grid_.rank()) std::fill(next.begin(), next.end(), 0);
        uint64_t off = 0;
        for (size_t i = bins; i-- > 0;) {
            next[i] += off;
            off += totals[i];
        }
        if (spare_spans()) {
            ordinals_.clear();
            ordinals_.reserve(lengths.size() + spare_spans());
        }
        ordinals_.resize(lengths.size());
        for (size_t i = 0; i < lengths.size(); ++i) ordinals_[i] = next[bin(lengths[i])]++;
        return off;
    }

    // Keep the sorted input intact until all root membership tests finish.
    void prune(RangeSpan& s, const IdT* labels, uint32_t round) {
        auto* first = entries_.data() + s.offset;
        for (uint32_t k = 0; k < s.length; ++k) {
            const IdT root = carried_labels_ ? first[k].real : (labels ? labels[k] : first[k].sub);
            if (carried_labels_) first[k].real = first[k].sub;
            first[k].key = root;
            if (!round || root == first[k].sub) continue;
            const auto it = std::lower_bound(first, first+s.length, root,
                [](const Entry& e, IdT id) { return e.sub < id; });
            if (it != first+s.length && it->sub == root && it->length >= first[k].length)
                first[k].key = UINT64_MAX;
        }
        if (round) s.length = std::remove_if(first, first+s.length,
            [](const Entry& e) { return e.key == UINT64_MAX; }) - first;
    }

    void slice(const RangeSpan& s, std::vector<RangeSpan>& dest) {
        yclust::detail::slice_bucket(s, entries_.data()+s.offset,
            [](const Entry& e) { return static_cast<IdT>(e.key); },
            [](const Entry& e) { return e.real; },
            [](const Entry& e) { return e.length; }, dest);
    }

    BucketCounts publish(const BucketCounts& local, const std::vector<uint32_t>& lengths) {
        const uint64_t in[] = {local.collisions, local.large};
        uint64_t totals[2]{};
        grid_.allreduce_sum_u64_array(in, totals, 2);
        const auto largest = static_cast<uint32_t>(grid_.allreduce_max_u64(local.largest));
        return {totals[0], totals[1], number_spans(lengths, largest), largest};
    }

    BucketCounts group_parallel(uint32_t round, uint32_t part) {
        auto timer = grid_.metrics().detail(MetricDetail::Runs);
        constexpr size_t width = 1u << 15;
        const auto n = entries_.size();
        blocks_.resize((n + width - 1) / width);
        // Adjacent blocks share a cut. Repeated cuts inside one large
        // equal-key run create empty blocks and only the first scans it.
        const auto cut = [&](size_t i) -> size_t {
            if (i >= n) return n;
            if (!i || entries_[i-1].key != entries_[i].key) return i;
            return std::upper_bound(entries_.begin()+i, entries_.end(), entries_[i].key,
                [](uint64_t k, const Entry& e) { return k < e.key; }) - entries_.begin();
        };
        for_blocks([&](size_t t, RunBlock& b) {
            const size_t end = cut((t+1)*width);
            b.runs.clear();
            b.slices.clear();
            b.label_start = 0;
            b.oversized = false;
            for (size_t i = cut(t*width); i < end;) {
                size_t j = i + 1;
                while (j < end && entries_[j].key == entries_[i].key) ++j;
                if (j - i > UINT32_MAX) {
                    b.oversized = true;
                    break;
                }
                if (j - i >= 2) {
                    b.runs.push_back({i, static_cast<uint32_t>(j-i)});
                    b.label_start += j-i;
                }
                i = j;
            }
        });
        size_t used = 0;
        bool oversized = false;
        for (auto& b : blocks_) {
            oversized |= b.oversized;
            const size_t count = b.label_start;
            b.label_start = used;
            used += count;
        }
        if (plan_.active > UINT32_MAX && grid_.allreduce_max_u64(oversized))
            throw CollectiveValidationError("LSH bucket exceeds RangeSpan width");
        const bool query = !carried_labels_ && (round || part);
        if (query) {
            labels_.resize(used);
            for_blocks([&](size_t, const RunBlock& b) {
                size_t pos = b.label_start;
                for (const auto& s : b.runs)
                    for (uint32_t k = 0; k < s.length; ++k)
                        labels_[pos++] = entries_[s.offset+k].sub;
            });
        }
        timer.next(MetricDetail::Labels);
        if (query) parents_.resolve_labels(labels_, part == 0, threads_, true);
        timer.next(MetricDetail::Prune);
        for_blocks([&](size_t, RunBlock& b) {
            size_t pos = b.label_start;
            for (auto& s : b.runs) {
                const auto len = s.length;
                prune(s, query ? labels_.data()+pos : nullptr, round);
                pos += len;
            }
        });
        timer.next(MetricDetail::Spans);
        for_blocks([&](size_t, RunBlock& b) {
            b.counts = {};
            for (const auto& s : b.runs) {
                if (s.length < 2) continue;
                ++b.counts.collisions;
                b.counts.largest = std::max(b.counts.largest, s.length);
                b.counts.large += s.length > 128;
                if (s.length > limit) slice(s, b.slices);
                else ++b.counts.spans;
            }
            b.counts.spans += b.slices.size();
        });
        BucketCounts local{};
        for (auto& b : blocks_) {
            b.span_start = local.spans;
            local.spans += b.counts.spans;
            local.collisions += b.counts.collisions;
            local.large += b.counts.large;
            local.largest = std::max(local.largest, b.counts.largest);
        }
        if (spare_spans()) {
            spans_.clear();
            spans_.reserve(local.spans + spare_spans());
        }
        spans_.resize(local.spans);
        lengths_.resize(local.spans);
        for_blocks([&](size_t, const RunBlock& b) {
            size_t pos = b.span_start, split = 0;
            for (const auto& s : b.runs) {
                if (s.length < 2) continue;
                if (s.length <= limit) {
                    spans_[pos] = s;
                    lengths_[pos++] = s.length;
                } else {
                    // All slices stay inside their original key interval.
                    // Number each by the length of its complete pruned run.
                    while (split < b.slices.size() && b.slices[split].offset < s.offset+s.length) {
                        spans_[pos] = b.slices[split++];
                        lengths_[pos++] = s.length;
                    }
                }
            }
        });
        return publish(local, lengths_);
    }

    // Ignore singletons before requesting labels. An item is pruned iff its
    // current root belongs to this exact bucket and is at least as long.
    BucketCounts group(uint32_t round, uint32_t part) {
        if (source_.parallel_buckets() && threads_ > 1 && entries_.size() >= 65536)
            return group_parallel(round, part);
        auto timer = grid_.metrics().detail(MetricDetail::Runs);
        spans_.clear();
        size_t used = 0;
        bool oversized = false;
        for (size_t i = 0; i < entries_.size();) {
            size_t j = i + 1;
            while (j < entries_.size() && entries_[j].key == entries_[i].key) ++j;
            if (j - i >= 2) {
                if (j - i > UINT32_MAX) {
                    oversized = true;
                    break;
                }
                spans_.push_back({used, static_cast<uint32_t>(j-i)});
                if (used != i)
                    std::move(entries_.begin()+i, entries_.begin()+j, entries_.begin()+used);
                used += j-i;
            }
            i = j;
        }
        if (plan_.active > UINT32_MAX && grid_.allreduce_max_u64(oversized))
            throw CollectiveValidationError("LSH bucket exceeds RangeSpan width");
        entries_.resize(used);
        std::vector<IdT> labels(carried_labels_ ? 0 : used);
        #pragma omp parallel for schedule(static) num_threads(threads_) if(used >= 16384)
        for (size_t i = 0; i < labels.size(); ++i) labels[i] = entries_[i].sub;
        timer.next(MetricDetail::Labels);
        if (!carried_labels_ && (round || part)) parents_.resolve_labels(labels, part == 0, threads_, source_.parallel_buckets());
        timer.next(MetricDetail::Prune);
        #pragma omp parallel for schedule(dynamic,256) num_threads(threads_) if(spans_.size() >= 4096)
        for (size_t b = 0; b < spans_.size(); ++b) {
            auto& s = spans_[b];
            prune(s, carried_labels_ ? nullptr : labels.data()+s.offset, round);
        }
        timer.next(MetricDetail::Spans);
        std::vector<IdT>().swap(labels);
        std::vector<RangeSpan> raw;
        raw.swap(spans_);
        spans_.reserve(raw.size() + spare_spans());
        std::vector<uint32_t> lengths;
        lengths.reserve(raw.size());
        BucketCounts local{};
        for (const auto s : raw) {
            if (s.length < 2) continue;
            ++local.collisions;
            local.largest = std::max(local.largest, s.length);
            local.large += s.length > 128;
            if (s.length > limit) slice(s, spans_);
            else spans_.push_back(s);
            lengths.resize(spans_.size(), s.length);
        }
        return publish(local, lengths);
    }

    void collect_parallel(unsigned wave, unsigned waves, WaveBuffer& out) {
        struct Counts { size_t spans = 0, items = 0; };
        constexpr size_t width = 4096;
        const size_t blocks = (spans_.size()+width-1)/width;
        std::vector<Counts> offsets(blocks);
        const int nt = static_cast<int>(std::min<size_t>(threads_, blocks));
        #pragma omp parallel for schedule(static) num_threads(nt)
        for (size_t b = 0; b < blocks; ++b) {
            Counts count{};
            for (size_t i = b*width; i < std::min((b+1)*width, spans_.size()); ++i) {
                if (ordinals_[i] % waves != wave) continue;
                ++count.spans;
                count.items += spans_[i].head_count + spans_[i].length;
            }
            offsets[b] = count;
        }
        Counts total{};
        for (auto& off : offsets) {
            const auto count = off;
            off = total;
            total.spans += count.spans;
            total.items += count.items;
        }
        const bool prepare = !source_.bucket_push() && source_.needs_pull() && !source_.prefetch_rows();
        const bool pull = prepare && source_.wants_ids();
        std::vector<IdT> ids(pull ? total.items : 0), roots(wave ? total.items : 0);
        out.ranges.resize(total.spans);
        out.order.resize(total.spans);
        out.items.resize(total.items);
        // Prefix offsets keep the wave byte-for-byte ordered by input span,
        // including the duplicated heads on every slice of a large bucket.
        #pragma omp parallel for schedule(dynamic,1) num_threads(nt)
        for (size_t b = 0; b < blocks; ++b) {
            size_t slot = offsets[b].spans, pos = offsets[b].items;
            const auto append = [&](uint64_t first, uint32_t n) {
                for (uint32_t k = 0; k < n; ++k) {
                    const auto& e = entries_[first+k];
                    out.items[pos] = {e.real, static_cast<IdT>(e.key),
                        static_cast<uint16_t>(std::min<uint32_t>(kLengthOverflowSentinel, e.length)), e.pos};
                    if (wave) roots[pos] = e.sub;
                    if (pull) ids[pos] = e.real;
                    ++pos;
                }
            };
            for (size_t i = b*width; i < std::min((b+1)*width, spans_.size()); ++i) {
                if (ordinals_[i] % waves != wave) continue;
                const auto& s = spans_[i];
                out.ranges[slot] = {pos, s.head_count + s.length};
                out.order[slot++] = static_cast<uint32_t>(ordinals_[i] / waves);
                append(s.head_offset, s.head_count);
                append(s.offset, s.length);
            }
        }
        if (wave) {
            parents_.resolve_labels(roots, false, threads_, true);
            #pragma omp parallel for schedule(static) num_threads(nt)
            for (size_t i = 0; i < total.items; ++i) out.items[i].prior_root = roots[i];
        }
        if (prepare) source_.prepare(ids.data(), ids.size());
    }

    // Rebuild only the requested wave. The preceding wave may have changed
    // labels even for buckets owned by another rank.
    void collect(unsigned wave, unsigned waves, std::vector<BucketItemT<IdT>>& items,
                 std::vector<RangeSpan>& ranges, std::vector<uint32_t>& order) {
        std::vector<IdT> ids;
        const bool prepare = !source_.bucket_push() && source_.needs_pull() && !source_.prefetch_rows();
        const bool pull = prepare && source_.wants_ids();
        size_t count = 0;
        for (size_t i = 0; i < spans_.size(); ++i) {
            if (ordinals_[i] % waves != wave) continue;
            const auto s = spans_[i];
            ranges.push_back({count, s.head_count + s.length});
            order.push_back(static_cast<uint32_t>(ordinals_[i] / waves));
            count += s.head_count + s.length;
        }
        items.reserve(count);
        if (pull) ids.reserve(count);
        std::vector<IdT> roots;
        if (wave) roots.reserve(count);
        const auto append = [&](uint64_t offset, uint32_t n) {
            for (uint32_t k = 0; k < n; ++k) {
                const auto& e = entries_[offset+k];
                items.push_back({e.real, static_cast<IdT>(e.key),
                    static_cast<uint16_t>(std::min<uint32_t>(kLengthOverflowSentinel, e.length)), e.pos});
                if (wave) roots.push_back(e.sub);
                if (pull) ids.push_back(e.real);
            }
        };
        for (size_t i = 0; i < spans_.size(); ++i) {
            if (ordinals_[i] % waves != wave) continue;
            const auto s = spans_[i];
            append(s.head_offset, s.head_count);
            append(s.offset, s.length);
        }
        if (wave) {
            parents_.resolve_labels(roots, false, threads_, source_.parallel_buckets());
            for (size_t i = 0; i < items.size(); ++i) items[i].prior_root = roots[i];
        }
        if (prepare) source_.prepare(ids.data(), ids.size());
    }

    // The reference DP deduplication and negative replay depend on the
    // complete wave. Chunk by *global* byte offset to fit MPI int counts.
    template<class T>
    uint64_t gather(const std::vector<T>& mine, std::vector<T>* out) {
        static_assert(std::is_trivially_copyable_v<T>);
        const uint64_t count = mine.size();
        std::vector<uint64_t> offsets(grid_.size()+1);
        {
            auto call = grid_.metrics().mpi(grid_.size());
            MPI_Allgather(&count, 1, MPI_UINT64_T, offsets.data()+1, 1, MPI_UINT64_T, grid_.comm());
        }
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        if (!offsets.back()) {
            if (out) out->clear();
            return 0;
        }
        checked_io(grid_.comm(), [&] { if (out) out->resize(offsets.back()); });
        constexpr uint64_t window = (1ULL << 29) / sizeof(T);
        std::vector<int> sizes(grid_.size()), starts(grid_.size());
        for (uint64_t base = 0; base < offsets.back(); base += window) {
            const uint64_t end = std::min(base+window, offsets.back());
            for (int r = 0; r < grid_.size(); ++r) {
                const auto lo = std::clamp(offsets[r], base, end);
                const auto hi = std::clamp(offsets[r+1], base, end);
                sizes[r] = static_cast<int>((hi-lo) * sizeof(T));
                starts[r] = static_cast<int>((lo-base) * sizeof(T));
            }
            const auto rank = grid_.rank();
            const auto first = std::max(base, offsets[rank]) - offsets[rank];
            const uint64_t remote = rank ? sizes[rank] : (end-base)*sizeof(T) - sizes[0];
            grid_.metrics().add_bytes(rank ? remote : 0, rank ? 0 : remote);
            auto call = grid_.metrics().mpi();
            MPI_Gatherv(sizes[rank] ? mine.data()+first : nullptr, sizes[rank], MPI_BYTE,
                        out ? out->data()+base : nullptr, sizes.data(), starts.data(),
                        MPI_BYTE, 0, grid_.comm());
        }
        return offsets.back();
    }

    // Small or multi-band waves replay on rank zero. Only a wave that can
    // cross the cap needs cutoff metadata. Its ungapped prefix either fills
    // the budget on its own, or only pending DP pairs can reach the cutoff.
    void replay_cutoff_lengths(BucketEdgeIndex<IdT>& index, const std::vector<Edge>& ungapped,
                               const std::vector<Task>& pending, bool prefix) {
        std::vector<IdT> ids;
        if (prefix) {
            for (const auto& edge : ungapped) {
                ids.push_back(edge.u);
                ids.push_back(edge.v);
            }
        } else {
            for (const auto& task : pending) {
                ids.push_back(task.query_id);
                ids.push_back(task.target_id);
            }
        }
        std::vector<ReplayLength> local, all;
        checked_io(grid_.comm(), [&] {
            if (ids.empty()) return;
            index.prepare(threads_);
            std::sort(ids.begin(), ids.end());
            ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
            local.reserve(ids.size());
            for (const auto id : ids) {
                const auto* entry = index.find(id);
                if (!entry) throw std::logic_error("Missing replay cutoff endpoint");
                local.push_back({id, entry->length});
            }
        });
        gather(local, grid_.rank() ? nullptr : &all);
        if (!grid_.rank()) source_.set_replay_lengths(std::move(all));
    }

    BucketEdgeCommit commit(std::vector<Edge>& edges, uint64_t remaining,
                            BucketEdgeIndex<IdT>& index, BucketCommitMode mode, CommitTiming* timing = nullptr) {
        auto meter = grid_.metrics().scope(MetricStage::Commit);
        const double start = MPI_Wtime();
        auto result = commit_bucket_edges(grid_, components_, basins_, provider_, source_.input_shards(),
                                          active_, edges, remaining, threads_, index,
                                          plan_.active >= 50000000ULL, mode, timing);
        connected += result.local_count;
        meter.add_work(result.local_count);
        merge_seconds += MPI_Wtime() - start;
        return result;
    }

    // Each pair belongs to one complete bucket. Keep the original direction,
    // diagonal and multiplicity for DP. collect() already prepared all ordinals.
    // Raw waves keep accepted edges. Other waves stage decisions for
    // selection while the same component and cache snapshots stay live.
    void align_local(std::vector<std::vector<Task>>& lists, std::vector<Edge>& passed,
                     EdgeValidationStats& stats, int team, BucketWave<IdT>* wave,
                     NodeDpStats* share = nullptr) {
        const auto& p = plan_.profile;
        const auto before = passed.size();
        const auto pending = std::accumulate(lists.begin(), lists.end(), size_t{0},
            [](size_t n, const auto& v) { return n + v.size(); });
        if (!pending && !share) return;
        if (!wave) {
            local_dp += pending;
            stats.pairs_banded_dp += pending;
        }
        const bool root_spans = wave && wave_cache_.roots();
        constexpr size_t tile = node_dp_detail::tile;
        std::vector<Task> batch;
        std::vector<AlignPairResult> results;
        batch.reserve(std::min(tile, pending));
        const auto run = [&] {
            const auto n = batch.size();
            if (!n && !share) return;
            const auto mode = lsh_alignment_coverage(p);
            const auto fail = root_spans ? FailSpanMode::RootNegOnly : FailSpanMode::None;
            bool done = false;
            if (share) {
                done = align_node_batch(*source_.node_dp(), source_, batch, results,
                                        p.similarity, p.coverage, mode, fail, team, *share);
                share = nullptr;  // The peer may have a different number of tiles.
            }
            if (!n) return;
            if (!done) {
                results.resize(n);
                align::align_banded_batch_provider_simd(provider_, batch.data(), results.data(), n,
                    p.similarity, p.coverage, mode, fail, team, threads_);
            }
            if (wave) wave->capture(batch, results, p, provider_, root_spans, team);
            else for (size_t i = 0; i < n; ++i) {
                if (!results[i].passed) continue;
                const auto& t = batch[i];
                passed.push_back({t.query_id, t.target_id, pack_identity_q15(results[i].identity), 0});
            }
            batch.clear();
        };
        for (auto& list : lists) {
            for (size_t offset = 0; offset < list.size();) {
                const size_t n = std::min(tile - batch.size(), list.size() - offset);
                batch.insert(batch.end(), list.begin()+offset, list.begin()+offset+n);
                offset += n;
                if (batch.size() == tile) run();
            }
            list.clear();
        }
        run();
        const size_t hits = passed.size() - before;
        local_passed += hits;
        stats.pairs_banded_accepted += hits;
        stats.validated_edges += hits;
    }

public:
    uint64_t rows = 0, filtered = 0, connected = 0;
    uint64_t local_waves = 0, local_dp = 0, local_passed = 0, gathered_dp = 0;
    uint64_t selected_waves = 0, discarded_dp = 0;
    double merge_seconds = 0;

    BucketShards(const MpiGrid& grid, const SeqProvider& provider, const OrdinalSource& source,
                 const PipelineOptions& opts, const ParentShards<IdT>& parents,
                 ComponentShards<IdT>& components, BasinShards<IdT>& basins)
        : grid_(grid), provider_(provider), source_(source), parents_(parents),
          components_(components), basins_(basins), threads_(static_cast<int>(opts.threads)),
          target_similarity_(opts.similarity), sketch_(grid, source, opts), cache_(grid) {}

    // Retain the mapping across finish() for basin grouping or CC emission.
    // An empty parent shard in a subset still returns a non-null pointer.
    const std::vector<IdT>* parent_active() const noexcept {
        return has_parent_active_ ? &parent_active_ : nullptr;
    }

    void release_parent_active() {
        has_parent_active_ = false;
        std::vector<IdT>().swap(parent_active_);
    }

    double begin(const BucketPlan* plan, const std::vector<IdT>* active, bool local_active = false) {
        auto meter = grid_.metrics().scope(MetricStage::Sketch);
        static_assert(std::is_trivially_copyable_v<BucketPlan>);
        if (plan) plan_ = *plan;
        MPI_Bcast(&plan_, sizeof(plan_), MPI_BYTE, 0, grid_.comm());
        release_parent_active();
        cache_mode_ = CacheMode::Unknown;
        wave_cache_.reset();
        active_ = active;
        sketch_.begin(plan_.profile, active, plan_.active, plan_.columns, plan_.band,
                      plan_.radix_bits, plan_.streamed, plan_.blacklist, local_active);
        subset_ = sketch_.subset();
        // Compare all boundaries on every rank, including empty tail shards.
        // Cascades and unequal sequence/parent partitions use the usual
        // collision-only label exchange instead of assuming aligned rows.
        aligned_labels_ = components_.local_enabled() && !subset_ && !source_.bucket_push();
        if (aligned_labels_) {
            const auto& offsets = source_.input_shards().shard_offsets();
            for (int r = 0; r <= grid_.size(); ++r)
                aligned_labels_ &= offsets[r] == parents_.begin_id(r);
        }
        if (components_.local_enabled() && !grid_.rank() && components_.local_verbose())
            std::cerr << "[P12] distributed sketch rows=" << plan_.active
                      << " labels=" << (aligned_labels_ ? "in-bucket" : "collision-query") << '\n';
        if (local_active && subset_) {
            components_.initialize_active(sketch_.active_offsets(), *active,
                                          sketch_.local_lengths(), parent_active_);
            has_parent_active_ = true;
        }
        rows += sketch_.local_rows();
        meter.add_work(sketch_.local_rows());
        checked_io(grid_.comm(), [&] { work_.resize(threads_); });
        initial_time_ = grid_.allreduce_max_f64(sketch_.seconds());
        return initial_time_;
    }

    BucketCounts partition(uint32_t round, uint32_t part, LshRoundTiming* timing = nullptr) try {
        auto meter = grid_.metrics().scope(MetricStage::Partition);
        const bool trace = source_.bucket_traces() != nullptr;
        const double start = trace ? MPI_Wtime() : 0;
        const double mpi = trace ? grid_.metrics().mpi_seconds() : 0;
        carried_labels_ = aligned_labels_ && (round || part);
        index_.release();
        sketch_.partition(round, part, entries_, carried_labels_,
                          carried_labels_ ? parents_.local_data() : nullptr, timing);
        meter.add_work(entries_.size());
        const auto counts = group(round, part);
        if (trace) {
            round_ = round;
            part_ = part;
            partition_s_ = MPI_Wtime() - start;
            partition_mpi_s_ = grid_.metrics().mpi_seconds() - mpi;
        }
        return counts;
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "[MPI] rank %d cannot allocate LSH partition scratch\n", grid_.rank());
        MPI_Abort(grid_.comm(), 1);
        throw;
    }

    void filter(unsigned wave, unsigned waves, NegativePairCache* neg, RootPairNegCache* root_neg,
                FilteredWave<IdT>* out) try {
        source_.clear_replay_lengths();
        auto meter = grid_.metrics().scope(MetricStage::Filter);
        auto* traces = source_.bucket_traces();
        auto* trace = traces ? &traces->append() : nullptr;
        const double start_filter = trace ? MPI_Wtime() : 0;
        const auto mpi_time = [&] { return trace ? grid_.metrics().mpi_seconds() : 0.; };
        const double start_mpi = mpi_time();
        double aligned_mpi = 0;
        const auto traffic = trace ? source_.bucket_traffic() : SequenceRma::Traffic{};
        const auto previous_dp = local_dp;
        if (trace) {
            trace->round = round_;
            trace->part = part_;
            trace->wave = wave;
            // Only the first wave of this partition pays for grouping.
            trace->partition_s = std::exchange(partition_s_, 0.);
            trace->partition_mpi_s = std::exchange(partition_mpi_s_, 0.);
        }
        // Before collecting any wave, the full partition and its original
        // ordinals are still available. Low-similarity passes always use
        // direct validation (the layout-sensitive interval starts at 0.62).
        if (auto* planner = source_.static_buckets(); planner && StaticBuckets::eligible(plan_.profile.similarity)) {
            if (!wave) {
                planner->rebalance(entries_, spans_, ordinals_, waves, threads_);
                if (trace) {
                    trace->allocation_s = MPI_Wtime() - start_filter;
                    trace->allocation_mpi_s = mpi_time() - start_mpi;
                }
            }
            if (trace) trace->allocation = planner->stats(wave);
        }
        WaveBuffer temporary;
        const bool parallel = source_.parallel_buckets() && threads_ > 1 && spans_.size() >= 16384;
        auto& data = parallel ? wave_buffer_ : temporary;
        auto& items = data.items;
        auto& ranges = data.ranges;
        auto& order = data.order;
        {
            auto timer = grid_.metrics().detail(MetricDetail::Collect);
            if (parallel) collect_parallel(wave, waves, data);
            else collect(wave, waves, items, ranges, order);
        }
        filtered += ranges.size();
        meter.add_work(ranges.size());
        // Preserve the original packet layout when a failed SIMD tail can
        // change the root cache. Only rank zero receives the CPU pointers.
        if (cache_mode_ == CacheMode::Unknown) {
            const float s = plan_.profile.similarity;
            // Intermediate passes use RootNegOnly. The final profile is
            // the requested similarity in this interval (no clamping).
            const bool sensitive = root_neg && s == target_similarity_ && s >= 0.62f && s < 0.80f;
            cache_mode_ = !neg ? CacheMode::Disabled :
                sensitive ? CacheMode::LayoutSensitive : CacheMode::Distributed;
            auto call = grid_.metrics().mpi();
            MPI_Bcast(&cache_mode_, sizeof(cache_mode_), MPI_BYTE, 0, grid_.comm());
        }
        const bool direct = cache_mode_ != CacheMode::LayoutSensitive;
        const bool select = direct && !raw_lsh_wave(plan_.active, plan_.band, waves);
        const bool share_dp = direct && source_.node_dp();
        if (!direct) cache_.prepare(items, ranges, plan_.profile, provider_, neg, root_neg);
        if (cache_mode_ == CacheMode::Distributed) wave_cache_.prepare(grid_, neg, root_neg);
        auto* pairs = direct ? wave_cache_.pairs() : cache_.pairs();
        auto* roots = direct ? wave_cache_.roots() : cache_.roots();
        BucketWave<IdT> selected;
        const bool prune = source_.bucket_prune();
        if (trace) {
            trace->collect_s = MPI_Wtime() - start_filter;
            trace->rows = items.size();
            trace->reps = prune ? 0 : items.size();
        }
        AnchorEdgeValidatorT<IdT> validator(plan_.profile, provider_, pairs, roots);
        std::vector<std::vector<Edge>> edges(threads_);
        std::vector<std::vector<Task>> tasks(threads_);
        EdgeValidationStats local{};
        for (auto& ws : work_) {
            ws.defer_neg_cache_writes = pairs != nullptr;
            ws.deferred_neg_updates.clear();
        }
        std::vector<Edge> aligned;
        // Keep complete spans together. A bucket wave may contain
        // much more data than can be reserved for one owner pull. In this
        // case every rank participates until the last local group finishes.
        // No CC mutation or negative cache update is visible between groups.
        const size_t rows = source_.bucket_push() ? 0 : source_.prefetch_rows();
        const bool demand = source_.bucket_on_demand();
        const size_t max_items = direct || demand ? std::min<size_t>(1u << 19, rows ? rows : 1u << 19) : rows;
        const size_t cap = demand ? source_.bucket_window_rows() : max_items;
        const auto compute_end = [&](size_t start) {
            if (!max_items || start == ranges.size()) return ranges.size();
            size_t stop = start + 1;
            while (stop < ranges.size() &&
                   ranges[stop].offset + ranges[stop].length - ranges[start].offset <= max_items)
                ++stop;
            return stop;
        };
        // Only the transport groups multiple compute batches. Never split
        // an existing span or move work across a CC snapshot boundary.
        struct Window {
            size_t start = 0, end = 0;
            size_t stops[8]{};
            int count = 0;
        };
        auto* worker = source_.bucket_worker();
        auto* profile = demand ? source_.bucket_profile() : nullptr;
        const auto previous = trace && profile ? *profile : BucketProfile{};
        PreparedWindow prepared, upcoming;
        const auto window = [&](size_t start) {
            Window w;
            w.start = w.end = start;
            if (start == ranges.size()) return w;
            do {
                const auto end = compute_end(w.end);
                if (w.count && ranges[end-1].offset + ranges[end-1].length - ranges[start].offset > cap) break;
                w.stops[w.count++] = w.end = end;
            } while (w.end < ranges.size() && cap > max_items && w.count < source_.bucket_window_batches());
            return w;
        };
        using Clock = BucketInterval::Clock;
        BucketInterval work;
        std::vector<BucketInterval> request_calls;
        double dp_time = 0;
        uint64_t dp_work = 0, largest = 0, selected_peak = 0;
        const auto compute = [&](const Window& w, bool async) {
            if (!w.count) return;
            if (profile) work.begin = Clock::now();
            const int team = async ? threads_ - source_.progress_threads() : threads_;
            size_t begin = w.start;
            for (int b = 0; b < w.count; ++b) {
                const size_t end = w.stops[b];
                #pragma omp parallel num_threads(team)
                {
                    const int t = omp_get_thread_num();
                    auto& ws = work_[t];
                    std::vector<Edge> accepted;
                    EdgeValidationStats stats{};
                    #pragma omp for schedule(dynamic, 8)
                    for (size_t i = begin; i < end; ++i) {
                        const auto s = ranges[i];
                        accepted.clear();
                        ws.cur_bucket_ord = order[i];
                        ws.cur_local_neg_seq = 0;
                        const auto before = tasks[t].size();
                        if (prune) {
                            if (!prepared.restore(i - w.start, s.offset, ws)) continue;
                            stats += validator.collect_prepared_tasks(ws, accepted, tasks[t]);
                        } else {
                            stats += validator.collect_gpu_tasks(items.data()+s.offset, s.length, ws, accepted, tasks[t]);
                        }
                        stats.pairs_banded_dp -= tasks[t].size()-before;
                        edges[t].insert(edges[t].end(), accepted.begin(), accepted.end());
                    }
                    #pragma omp critical
                    local += stats;
                }
                // Defer the last main-thread batch. Workers cannot call MPI
                // and a rank without a window still has to meet its partner.
                if (direct && !(share_dp && !async && end == ranges.size())) {
                    const auto start = Clock::now();
                    const auto before = local_dp;
                    const auto staged = selected.size();
                    if (async) {
                        // This host and its OpenMP workers cannot enter MPI,
                        // including MPI_Wtime and the ordinary stage scopes.
                        align_local(tasks, aligned, local, team, select ? &selected : nullptr);
                        dp_work += select ? selected.size() - staged : local_dp - before;
                        largest = std::max(largest, local_dp - before);
                    } else {
                        auto timer = grid_.metrics().scope(MetricStage::LocalDP);
                        align_local(tasks, aligned, local, team, select ? &selected : nullptr);
                        timer.add_work(local_dp - before);
                    }
                    if (select) selected_peak = std::max<uint64_t>(selected_peak, selected.size() - staged);
                    const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
                    if (trace) trace->dp_s += elapsed;
                    if (async) dp_time += elapsed;
                    if (out) out->alignment_seconds += elapsed;
                }
                begin = end;
            }
            if (profile) work.end = Clock::now();
        };

        std::vector<IdT> fetch;
        std::vector<PulledPackedSeqBatch> standby;
        Window current;
        bool initial = true;
        for (;;) {
            const Window next = window(current.end);
            // Only collective request/reply transports require empty windows
            // on exhausted ranks. Passive RMA targets remain available.
            if (rows && !source_.rma_enabled()) {
                const double start = profile ? MPI_Wtime() : 0.;
                const auto active = grid_.allreduce_max_u64(next.count != 0);
                if (profile) profile->gate += MPI_Wtime() - start;
                if (!active) break;
            } else if (!next.count) break;
            const bool pipeline = worker && !initial;
            const auto first = next.count ? ranges[next.start].offset : 0;
            const auto last = next.count ? ranges[next.end-1].offset + ranges[next.end-1].length : 0;
            BucketInterval io;
            double retry = 0;
            work = {};
            if (rows) {
                // Plan before starting the worker. It reuses work_ for the
                // previous window while this thread pulls the next one.
                if (prune) {
                    const double start = trace ? MPI_Wtime() : 0;
                    const auto kept = prepare_window(validator, data, next.start, next.end, upcoming, local);
                    if (trace) {
                        trace->reps += kept;
                        trace->plan_s += MPI_Wtime() - start;
                    }
                }
                std::future<void> pending;
                bool ready = true;
                std::optional<BucketProgressPlace> place;
                if (profile) io.begin = Clock::now();
                try {
                    auto timer = grid_.metrics().detail(MetricDetail::Fetch);
                    if (demand) {
                        std::function<bool()> start;
                        if (pipeline) start = [&] {
                            if (!current.count) return false;
                            pending = worker->start([&] { compute(current, true); });
                            place.emplace(threads_);
                            return true;
                        };
                        const auto* input = next.count ? items.data() + first : items.data();
                        ready = source_.prepare_bucket(prune ? upcoming.reps.data() : input,
                            last - first, pipeline ? &standby : nullptr, start,
                            prune ? upcoming.selected.data() : nullptr, trace ? &request_calls : nullptr);
                    } else {
                        fetch.clear();
                        fetch.reserve(last - first);
                        for (auto j = first; j < last; ++j) fetch.push_back(items[j].seq_id);
                        source_.prepare(fetch.data(), fetch.size());
                    }
                } catch (...) {
                    if (pending.valid()) pending.wait();
                    throw;
                }
                if (profile) io.end = Clock::now();
                place.reset();
                if (pending.valid()) {
                    try {
                        pending.get();
                    } catch (...) {
                        // A worker error is rank-local. Do not let peers hang
                        // in the next window's collective or commit.
                        std::fprintf(stderr, "[MPI] rank %d bucket worker failed\n", grid_.rank());
                        MPI_Abort(grid_.comm(), 1);
                        throw;
                    }
                    if (profile) {
                        ++profile->launched;
                        profile->worker_dp_tasks += dp_work;
                    }
                    grid_.metrics().worker_dp(dp_time, select ? 0 : dp_work, largest);
                    dp_time = 0;
                    dp_work = largest = 0;
                } else if (pipeline) {
                    compute(current, false);
                }
                if (!ready) {
                    // A full-length pull or tight budget requires the whole
                    // slot. Release the standby storage before retrying.
                    std::vector<PulledPackedSeqBatch>().swap(standby);
                    const auto start = Clock::now();
                    auto timer = grid_.metrics().detail(MetricDetail::Fetch);
                    source_.prepare_bucket(next.count ? items.data() + first : items.data(), last - first,
                                           nullptr, {}, nullptr, trace ? &request_calls : nullptr);
                    if (profile) {
                        ++profile->drained;
                        // Both fetch intervals are disjoint from verification.
                        retry = std::chrono::duration<double>(Clock::now() - start).count();
                    }
                } else if (pipeline) source_.advance_bucket(standby);
                // The requester and worker have joined. Only time inside
                // requester MPI calls outside the compute interval is exposed.
                if (trace) {
                    for (const auto& call : request_calls) {
                        trace->fetch_mpi_s += call.seconds();
                        trace->fetch_hidden_mpi_s += call.overlap(work);
                    }
                    request_calls.clear();
                }
            }
            current = next;
            if (prune) std::swap(prepared, upcoming);
            if (!worker) compute(current, false);
            if (profile) profile->record(io, work, initial, false, retry);
            initial = false;
        }
        if (worker && !initial) {
            work = {};
            compute(current, false);
            if (profile) profile->record({}, work, false, true);
        }
        if (share_dp) {
            NodeDpStats node;
            node.peer = grid_.shm_to_world_rank(grid_.shm_rank() ^ 1);
            const auto start = Clock::now();
            const double mpi = grid_.metrics().mpi_seconds();
            const auto before = local_dp;
            const auto staged = selected.size();
            align_local(tasks, aligned, local, threads_, select ? &selected : nullptr, &node);
            node.mpi_s = grid_.metrics().mpi_seconds() - mpi;
            // Keep the two node fences in Pull/Filter. Charge local packing,
            // dispatch and execution once, just like provider-backed DP.
            const double elapsed = std::chrono::duration<double>(Clock::now() - start).count() - node.mpi_s;
            grid_.metrics().worker_dp(elapsed, local_dp - before, local_dp - before);
            if (select) selected_peak = std::max<uint64_t>(selected_peak, selected.size() - staged);
            if (profile) profile->compute += elapsed;
            if (out) out->alignment_seconds += elapsed;
            if (trace) {
                trace->dp_s += elapsed;
                trace->node = node;
            }
        }
        std::vector<PulledPackedSeqBatch>().swap(standby);
        if (prune) {
            prepared = {};
            upcoming = {};
        }
        if (direct) std::vector<std::vector<Task>>().swap(tasks);
        // Reuse ordinary buffers across rounds. Let large transient waves go
        // before the CC exchange and the next partition's receive buffers.
        const bool release_wave = !parallel || items.capacity()*sizeof(BucketItemT<IdT>) +
                         ranges.capacity()*sizeof(RangeSpan) +
                         order.capacity()*sizeof(uint32_t) > (512ULL << 20);
        if (!components_.local_enabled() && release_wave) data = {};

        const auto join = [&](auto& dst, auto&& get) {
            size_t n = 0;
            for (int t = 0; t < threads_; ++t) n += get(t).size();
            dst.reserve(n);
            for (int t = 0; t < threads_; ++t) {
                auto& src = get(t);
                dst.insert(dst.end(), src.begin(), src.end());
                std::decay_t<decltype(src)>().swap(src);
            }
        };
        std::vector<Edge> accepted;
        join(accepted, [&](int t) -> auto& { return edges[t]; });
        const auto remaining = out ? out->remaining : 0;
        auto& index = index_;
        if (trace) trace->sync.ranks = grid_.size();
        PipelineMetrics::SyncScope arrivals(grid_.metrics(), trace ? &trace->sync : nullptr);
        if (select) {
            const double start = MPI_Wtime();
            const double mpi = mpi_time();
            const size_t n = selected.select(grid_, threads_, aligned);
            // Charge time at the window and logical work only after dedup.
            grid_.metrics().worker_dp(0., n, selected_peak);
            ++selected_waves;
            discarded_dp += selected.size() - n;
            local_dp += n;
            local_passed += aligned.size();
            local.pairs_banded_dp += n;
            local.pairs_banded_accepted += aligned.size();
            local.validated_edges += aligned.size();
            if (trace) {
                trace->select_mpi_s = mpi_time() - mpi;
                trace->select_end = trace->sync.count;
                trace->select_s = MPI_Wtime() - start;
            }
        }
        if (trace && profile) {
            trace->windows = profile->windows - previous.windows;
            trace->fetch_s = profile->fetch - previous.fetch;
            trace->first_s = profile->first - previous.first;
            trace->overlap_s = profile->concurrent - previous.concurrent;
            trace->compute_s = profile->compute - previous.compute;
        }
        const double first_commit = trace ? MPI_Wtime() : 0;
        if (trace) {
            trace->dp_tasks = local_dp - previous_dp;
            trace->ready_s = first_commit - start_filter;
        }
        const auto result = commit(accepted, remaining, index, direct
            ? BucketCommitMode::Ungapped : BucketCommitMode::CoordinatorPrefix, trace ? &trace->u : nullptr);
        if (result.fallback) gather(accepted, out ? &out->accepted : nullptr);
        if (out) out->retained += result.retained;
        if (trace) trace->first_commit_s = MPI_Wtime() - first_commit;
        if (direct) {
            ++local_waves;
            // The existing LSH summary charges this commit to BandedSW.
            PipelineMetrics::SyncScope exclude_aligned(grid_.metrics(), nullptr);
            const double mpi = mpi_time();
            const double start = MPI_Wtime();
            std::vector<Edge>().swap(accepted);
            // All ranks commit, including empty workers. Preserve priority of
            // the ungapped prefix over DP edges when the global budget binds.
            const auto dp = commit(aligned, out ? remaining - result.retained : 0,
                                   index, BucketCommitMode::Aligned, trace ? &trace->d : nullptr);
            if (trace) {
                trace->second_commit_s = MPI_Wtime() - start;
                aligned_mpi = mpi_time() - mpi;
            }
            if (out) {
                out->retained += dp.retained;
                out->alignment_seconds += MPI_Wtime() - start;
            }
        } else {
            std::vector<Task> pending;
            join(pending, [&](int t) -> auto& { return tasks[t]; });
            gathered_dp += pending.size();
            const auto count = gather(pending, out ? &out->tasks : nullptr);
            if (source_.rma_enabled() && (result.fallback ||
                    (result.budget_left && count > result.budget_left)))
                replay_cutoff_lengths(index, accepted, pending, result.fallback);
        }
        if (components_.local_enabled()) {
            const double stamp = MPI_Wtime();
            components_.finish_wave(subset_ ? nullptr : &items,
                !subset_ && source_.input_shards().all_shards_local_or_shm() ? &provider_ : nullptr,
                trace ? &trace->cc : nullptr);
            if (trace) trace->cc_s = MPI_Wtime() - stamp;
            merge_seconds += MPI_Wtime() - stamp;
            if (release_wave) data = {};
        }
        if (trace) trace->cache_begin = trace->sync.count;
        if (cache_mode_ == CacheMode::Distributed) {
            const double start = MPI_Wtime();
            const double mpi = mpi_time();
            selected.publish(grid_, wave_cache_, parents_, index, subset_,
                             components_.local_enabled(), threads_, work_);
            if (trace) {
                trace->cache_mpi_s = mpi_time() - mpi;
                trace->cache_s = MPI_Wtime() - start;
            }
        }
        if (wave + 1 == waves) index.release();
        std::vector<EdgeValidationStats> stats(out ? grid_.size() : 0);
        const double gather_start = trace ? MPI_Wtime() : 0;
        {
            auto call = grid_.metrics().mpi();
            MPI_Gather(&local, sizeof(local), MPI_BYTE, stats.data(), sizeof(local), MPI_BYTE, 0, grid_.comm());
        }
        if (trace) trace->gather_s = MPI_Wtime() - gather_start;
        if (out) for (const auto& s : stats) out->stats += s;
        if (!direct && pairs) {
            uint64_t n = 0;
            for (const auto& ws : work_) n += ws.deferred_neg_updates.size();
            // Match the CPU's all-or-nothing cap before allocating any
            // global replay buffer. Never apply a per-rank prefix.
            if (grid_.allreduce_sum_u64(n) <= (2ULL << cache_.pairs()->log2_slots())) {
                std::vector<Update> deferred;
                join(deferred, [&](int t) -> auto& { return work_[t].deferred_neg_updates; });
                gather(deferred, out ? &out->deferred : nullptr);
            } else if (out) out->deferred.clear();
        }
        if (trace) {
            trace->pull_mpi_s = mpi_time() - start_mpi - aligned_mpi
                              + trace->fetch_mpi_s - trace->fetch_hidden_mpi_s;
            trace->filter_s = MPI_Wtime() - start_filter;
            const auto end = source_.bucket_traffic();
            trace->records = end.records - traffic.records;
            trace->bytes = end.bytes - traffic.bytes;
            trace->request_bytes = end.request_bytes - traffic.request_bytes;
            trace->metadata_bytes = end.metadata_bytes - traffic.metadata_bytes;
            trace->miss_bytes = end.miss_bytes - traffic.miss_bytes;
        }
    } catch (const std::bad_alloc&) {
        std::fprintf(stderr, "[MPI] rank %d cannot allocate LSH wave scratch\n", grid_.rank());
        MPI_Abort(grid_.comm(), 1);
        throw;
    }

    double finish() {
        source_.clear_replay_lengths();
        const auto seconds = grid_.allreduce_max_f64(sketch_.seconds()) - initial_time_;
        sketch_.clear();
        index_.release();
        wave_cache_.reset();
        active_ = nullptr;
        std::vector<Entry>().swap(entries_);
        std::vector<RangeSpan>().swap(spans_);
        std::vector<uint64_t>().swap(ordinals_);
        std::vector<RunBlock>().swap(blocks_);
        std::vector<IdT>().swap(labels_);
        std::vector<uint32_t>().swap(lengths_);
        wave_buffer_ = {};
        std::vector<EdgeValidatorWorkspaceT<IdT>>().swap(work_);
        return seconds;
    }
};

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
