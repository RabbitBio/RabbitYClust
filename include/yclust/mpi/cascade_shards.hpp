#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/cascade_store.hpp"
#include "yclust/mpi/cascade_meta.hpp"
#include "yclust/mpi/cascade_stats.hpp"
#include "yclust/mpi/parent_shards.hpp"

#include <algorithm>
#include <cstring>
#include <functional>
#include <iostream>
#include <numeric>
#include <optional>

namespace yclust::mpi {

enum class CascadeOp : uint8_t { Sample, Translate, Advance, Flatten, Boundary, Read, Range, Write, Emit, Summary };

namespace cascade_detail {

// Each stream rounds up by <1 record. Even a relay sees at most
// (min_lanes+1) sources times 2*num_groups destinations, i.e. <=4P streams.
// Reserve 2 slots per stream for rounding and framing (at most 16 bytes
// per assignment and 12 per frame). A tiny target still allows O(P) framing.
constexpr uint64_t writeback_target = 1u << 22;
constexpr uint64_t writeback_waves(uint64_t peak, uint64_t ranks, uint64_t target = writeback_target) {
    const auto budget = target - std::min(target / 2, 8 * ranks);
    return peak ? 1 + (peak - 1) / budget : 0;
}

// Count each source and each destination once, plus the load passing through
// each first-hop relay. All three tables together have O(P) entries per rank.
// A ragged group's extra lane can share a regular lane for transport. Charge
// the entire extra column to the busiest regular lane, regardless of which
// relay the grid chooses. This also bounds the second hop and tail handoff.
inline uint64_t writeback_peak(const MpiGrid& grid, const std::vector<uint64_t>& counts) {
    const size_t p = grid.size(), width = grid.min_lanes() + 1;
    const size_t slots = grid.num_groups() * width;
    std::vector<uint64_t> local(p + 2 * slots), global(local.size());
    for (int dst = 0; dst < grid.size(); ++dst) {
        const auto coord = grid.rank_to_coord(dst);
        local[grid.rank()] += counts[dst];
        local[p + coord.grp * width + coord.lane] += counts[dst];
        local[p + slots + grid.my_group() * width + coord.lane] += counts[dst];
    }
    grid.allreduce_sum_u64_array(local.data(), global.data(), global.size());
    uint64_t peak = *std::max_element(global.begin(), global.begin() + p);
    for (size_t base = p; base < global.size(); base += width) {
        const auto row = global.begin() + base;
        const auto tail = row + grid.min_lanes();
        peak = std::max(peak, *std::max_element(row, tail) + *tail);
    }
    return peak;
}

} // namespace cascade_detail

// Persistent state is partitioned by original input ordinal. This domain
// survives pass-local CC resets, empty passes and changing active prefixes.
template<class IdT>
class CascadeShards final : public CascadeStore<IdT> {
    using Notify = std::function<void(CascadeOp,size_t,uint64_t)>;
    static constexpr auto window = CascadeStore<IdT>::window;
    struct Change { IdT id, value; };
    struct Request { IdT id; uint32_t slot; int rank; };

    const MpiGrid& grid_;
    const DistSeqStore& input_;
    const ParentShards<IdT>& parents_;
    int threads_;
    bool verbose_;
    Notify notify_;
    uint64_t start_, count_;
    uint64_t first_ = 0, active_count_;
    bool subset_ = false;
    size_t passes_ = 1;
    std::vector<IdT> direct_, active_;
    std::vector<IdT> multi_;
    std::vector<uint64_t> multi_offsets_;
    // Local rank/select directory. Never keep a global inverse on rank 0.
    std::vector<uint64_t> bits_;
    std::vector<IdT> prefix_;
    std::optional<CascadeMeta<IdT>> metadata_;
    const std::vector<IdT>* parent_active_ = nullptr;

    MPI_Datatype type() const { return sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T; }
    int owner(IdT id) const {
        const auto& offsets = input_.shard_offsets();
        return int(std::upper_bound(offsets.begin(), offsets.end(), id) - offsets.begin()) - 1;
    }
    // Bound receive memory even if all ranks query one root at the same time.
    size_t batch() const { return std::clamp<size_t>((1u<<22) / grid_.size(), 1, window); }
    void identity() {
        if (direct_.size() == count_) return;
        direct_.resize(count_);
        #pragma omp parallel for schedule(static) num_threads(threads_) if(count_ >= 65536)
        for (size_t i = 0; i < count_; ++i) direct_[i] = static_cast<IdT>(start_+i);
    }

    template<class Owner, class Lookup>
    void lookup(const IdT* ids, IdT* out, size_t n, Owner locate, Lookup value) const {
        std::vector<Request> send, received;
        send.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            const auto id = ids[i];
            if (locate(id) == grid_.rank()) out[i] = value(id);
            else send.push_back({id, static_cast<uint32_t>(i), grid_.rank()});
        }
        grid_.route_2d_pods(send.data(), send.size(),
            [&](const Request& q) { return locate(q.id); }, received, threads_);
        for (auto& q : received) q.id = value(q.id);
        grid_.route_2d_pods(received.data(), received.size(),
            [](const Request& q) { return q.rank; }, send, threads_);
        for (const auto& q : send) out[q.slot] = q.id;
    }

    void patch(const IdT* ids, const IdT* values, size_t n) {
        std::vector<Change> send, recv;
        send.reserve(n);
        // Exactly one basin owns each assigned ordinal. Later passes touch
        // only their old roots, leaving inactive members' direct links intact.
        bool invalid = false;
        for (size_t i = 0; i < n; ++i) {
            if (ids[i] >= total_size() || values[i] >= total_size()) {
                invalid = true;
                continue;
            }
            if (ids[i] >= start_ && ids[i] < start_ + count_)
                direct_[ids[i]-start_] = values[i];
            else send.push_back({ids[i], values[i]});
        }
        if (grid_.allreduce_max_u64(invalid))
            throw CollectiveValidationError("Cascade assignment outside the input");
        grid_.route_2d_pods(send.data(), send.size(),
            [&](const Change& x) { return owner(x.id); }, recv, threads_);
        for (const auto& x : recv) direct_[x.id-start_] = x.value;
    }

    void validate_ids(const IdT* ids, size_t n) const {
        for (size_t i = 0; i < n; ++i)
            if (ids[i] >= total_size()) throw std::out_of_range("Invalid cascade ordinal");
    }

    void query(const IdT* ids, IdT* values, size_t n, bool translate) const {
        if (grid_.rank()) n = 0;
        lookup(ids, values, n, [&](IdT id) { return owner(id); }, [&](IdT id) -> IdT {
            const auto i = id - start_;
            if (!translate) return direct_[i];
            const auto bit = uint64_t{1} << (i & 63);
            const auto word = i >> 6;
            if (!(bits_[word] & bit)) return invalid_seq_id<IdT>();
            return prefix_[word] + __builtin_popcountll(bits_[word] & (bit-1));
        });
    }

    void range(uint64_t base, IdT* out, size_t n, bool boundary = false, IdT* roots = nullptr) {
        auto meter = grid_.metrics().scope(MetricStage::Cascade);
        const auto& offsets = boundary ? multi_offsets_ : input_.shard_offsets();
        if (offsets.empty() || base > offsets.back() || n > offsets.back() - base)
            throw CollectiveValidationError("Invalid cascade range");
        std::vector<int> lens(grid_.size()), pos(grid_.size());
        for (int r = 0; r < grid_.size(); ++r) {
            const auto lo = std::clamp(offsets[r], base, base+n);
            pos[r] = static_cast<int>(lo-base);
            lens[r] = static_cast<int>(std::clamp(offsets[r+1], base, base+n)-lo);
        }
        const int m = lens[grid_.rank()];
        const auto first = offsets[grid_.rank()];
        const auto* ptr = m ? (boundary ? multi_ : direct_).data() + (std::max(base, first)-first) : nullptr;
        const auto remote = (grid_.rank() ? m : n-m) * sizeof(IdT) * (boundary ? 2 : 1);
        meter.add_bytes(grid_.rank() ? remote : 0, grid_.rank() ? 0 : remote);
        {
            auto call = grid_.metrics().mpi();
            MPI_Gatherv(ptr, m, type(), out, lens.data(), pos.data(), type(), 0, grid_.comm());
        }
        if (!boundary) return;
        std::vector<IdT> local(m);
        for (int i = 0; i < m; ++i) local[i] = direct_[ptr[i]-start_];
        {
            auto call = grid_.metrics().mpi();
            MPI_Gatherv(local.data(), m, type(), roots, lens.data(), pos.data(), type(), 0, grid_.comm());
        }
        if (base+n == offsets.back()) {
            std::vector<IdT>().swap(multi_);
            multi_offsets_.clear();
        }
    }

    void compact(bool weighted) {
        auto meter = grid_.metrics().scope(MetricStage::Cascade);
        ++passes_;
        if (weighted) {
            if (!metadata_) metadata_.emplace(grid_, input_, threads_);
            metadata_->advance(active(), direct_);
        }
        // Each active list is already sorted in original order. The prefix
        // over contiguous input owners gives exactly the serial stable IDs.
        if (!subset_) {
            active_.reserve(count_);
            for (size_t i = 0; i < count_; ++i)
                if (direct_[i] == start_+i) active_.push_back(static_cast<IdT>(start_+i));
        } else {
            active_.erase(std::remove_if(active_.begin(), active_.end(),
                [&](IdT id) { return direct_[id-start_] != id; }), active_.end());
        }
        meter.add_work(active_.size());
        subset_ = true;
        first_ = grid_.exscan_sum_u64(active_.size());
        active_count_ = grid_.allreduce_sum_u64(active_.size());
        bits_.assign((count_+63)/64, 0);
        for (const auto id : active_) {
            const auto i = id-start_;
            bits_[i>>6] |= uint64_t{1} << (i&63);
        }
        prefix_.resize(bits_.size());
        uint64_t cursor = first_;
        for (size_t i = 0; i < bits_.size(); ++i) {
            prefix_[i] = static_cast<IdT>(cursor);
            cursor += __builtin_popcountll(bits_[i]);
        }
        if (!grid_.rank() && verbose_)
            std::cerr << "[MPI] Active shard on rank 0: " << active_.size() << " of " << active_count_ << '\n';
    }

    void sample_ids(std::vector<IdT>& ids) const {
        const size_t n = std::min<uint64_t>(4096, active_count_);
        std::vector<IdT> local(n);
        for (size_t k = 0; k < n; ++k) {
            const uint64_t i = k * active_count_ / n;
            if (i >= first_ && i < first_ + active_.size()) local[k] = active_[i-first_];
        }
        if (!grid_.rank()) ids.resize(n);
        MPI_Reduce(local.data(), ids.data(), static_cast<int>(n), type(), MPI_MAX, 0, grid_.comm());
    }

    // Resolve only non-self entries. A member needs boundary checking iff
    // the original direct parent differs from the final root. Earlier blocks
    // may already be shortened, but can never change that terminal root.
    uint64_t finish_chain(bool boundary) {
        auto meter = grid_.metrics().scope(MetricStage::Cascade);
        metadata_.reset();
        std::vector<IdT>().swap(active_);
        std::vector<IdT>().swap(prefix_);
        std::vector<uint64_t>().swap(bits_);
        subset_ = false;
        active_count_ = total_size();
        const size_t step = batch();
        const size_t peak = grid_.allreduce_max_u64(count_);
        multi_.clear();
        std::vector<IdT> keys;
        std::vector<uint32_t> pos;
        for (size_t base = 0; base < peak; base += step) {
            keys.clear();
            pos.clear();
            for (size_t i = base; i < std::min<uint64_t>(count_,base+step); ++i) {
                if (direct_[i] == start_+i) continue;
                pos.push_back(i-base);
                keys.push_back(direct_[i]);
            }
            for (size_t hop = 0; grid_.allreduce_max_u64(keys.size()); ++hop) {
                if (hop >= passes_) throw CollectiveValidationError("Cascade parent cycle");
                const auto prev = keys;
                lookup(prev.data(), keys.data(), keys.size(), [&](IdT id) { return owner(id); },
                       [&](IdT id) { return direct_[id-start_]; });
                size_t n = 0;
                for (size_t i = 0; i < keys.size(); ++i) {
                    if (keys[i] != prev[i]) {
                        keys[n] = keys[i];
                        pos[n++] = pos[i];
                    } else {
                        const auto j = base + pos[i];
                        if (boundary && direct_[j] != keys[i]) multi_.push_back(start_+j);
                        direct_[j] = keys[i];
                    }
                }
                keys.resize(n);
                pos.resize(n);
            }
        }
        if (!boundary) return 0;
        // Keep member IDs with their original owner until the boundary
        // length gate consumes them, one bounded interval at a time.
        multi_offsets_.assign(grid_.size()+1, 0);
        const uint64_t local = multi_.size();
        MPI_Allgather(&local, 1, MPI_UINT64_T, multi_offsets_.data()+1, 1, MPI_UINT64_T, grid_.comm());
        std::partial_sum(multi_offsets_.begin(), multi_offsets_.end(), multi_offsets_.begin());
        return multi_offsets_.back();
    }

    uint64_t components(PipelineStats& stats, bool last) {
        auto meter = grid_.metrics().scope(MetricStage::Cascade);
        identity();
        const auto n = parents_.local_size();
        const auto first = parents_.begin_id(grid_.rank());
        const auto* links = parents_.local_data();
        PipelineStats intermediate{};
        summarize_shards(grid_, input_, links, n, last ? stats : intermediate, threads_, true);
        if (!last) stats.non_singleton_basins = intermediate.non_singleton_basins;
        uint64_t roots = 0;
        const auto peak = grid_.allreduce_max_u64(n);
        std::vector<IdT> members, reps;
        const auto step = batch();
        for (size_t base = 0; base < peak; base += step) {
            members.clear();
            reps.clear();
            for (size_t i = base; i < std::min(n,base+step); ++i) {
                if (links[i] == first+i) { ++roots; continue; }
                members.push_back(parent_active_ ? (*parent_active_)[i] : first+i);
                reps.push_back(links[i]);
            }
            // The CC priority is longest sequence, then smallest ordinal.
            // Pass indices are stable, so the root already is the CPU winner.
            if (parent_active_)
                lookup(reps.data(), reps.data(), reps.size(),
                       [&](IdT id) { return parents_.owner_of(id); },
                       [&](IdT id) { return (*parent_active_)[id-first]; });
            patch(members.data(), reps.data(), reps.size());
        }
        return grid_.allreduce_sum_u64(roots);
    }

public:
    CascadeShards(const MpiGrid& grid, const DistSeqStore& input, const ParentShards<IdT>& parents,
                  int threads, bool verbose, Notify notify)
        : grid_(grid), input_(input), parents_(parents), threads_(threads), verbose_(verbose),
          notify_(std::move(notify)), start_(input.global_id_offset()), count_(input.local_num_sequences()),
          active_count_(input.global_num_sequences()) {}

    const std::vector<IdT>* active() const override { return subset_ ? &active_ : nullptr; }
    const std::vector<IdT>& local() const { return direct_; }
    int threads() const override { return threads_; }
    size_t total_size() const override { return input_.global_num_sequences(); }
    uint64_t active_count() const override { return active_count_; }
    void parent_active(const std::vector<IdT>* ids) { parent_active_ = ids; }
    auto fetch_meta(const std::vector<IdT>& sorted) const { return metadata_->fetch(sorted); }

    // Basin workers already have sorted ordinals. Split every source/owner
    // stream across the same number of waves, proportional to the busiest
    // sender, receiver or relay.
    template<uint64_t TargetRecords = cascade_detail::writeback_target>
    void collect(const std::vector<IdT>& ids, const std::vector<IdT>& reps) {
        static_assert(TargetRecords > 0);
        const auto total = total_size();
        int invalid = 0, unordered = 0;
        if (ids.size() == reps.size()) {
            #pragma omp parallel for schedule(static) num_threads(threads_) if(ids.size() >= 65536) reduction(|:invalid,unordered)
            for (size_t i = 0; i < ids.size(); ++i) {
                invalid |= ids[i] >= total || reps[i] >= total;
                unordered |= i && ids[i] <= ids[i-1];
            }
        }
        const auto status = grid_.allreduce_max_u64(ids.size() != reps.size() ? 3 : invalid ? 2 : unordered);
        if (status == 3) throw CollectiveValidationError("Mismatched cascade assignments");
        if (status == 2) throw CollectiveValidationError("Cascade assignment outside the input");
        identity();
        if (status == 1) {
            // Preserve input order for other callers without a full-size permutation.
            const auto peak = grid_.allreduce_max_u64(ids.size());
            const auto step = batch();
            for (size_t base = 0; base < peak; base += step) {
                const size_t n = base < ids.size() ? std::min(step, ids.size()-base) : 0;
                patch(n ? ids.data()+base : nullptr, n ? reps.data()+base : nullptr, n);
            }
            return;
        }

        const int p = grid_.size(), me = grid_.rank();
        const auto& cuts = input_.shard_offsets();
        std::vector<uint64_t> cursor(p), counts(p);
        auto first = ids.begin();
        for (int dst = 0; dst < p; ++dst) {
            const auto end = std::lower_bound(first, ids.end(), cuts[dst+1]);
            cursor[dst] = first - ids.begin();
            counts[dst] = end - first;
            first = end;
        }
        #pragma omp parallel for schedule(static) num_threads(threads_) if(counts[me] >= 65536)
        for (uint64_t i = cursor[me]; i < cursor[me] + counts[me]; ++i)
            direct_[ids[i] - start_] = reps[i];
        counts[me] = 0;

        const auto peak = cascade_detail::writeback_peak(grid_, counts);
        const auto waves = cascade_detail::writeback_waves(peak, p, TargetRecords);
        if (!waves) return;
        std::vector<uint64_t> bytes(p), offsets(p+1);
        std::vector<Change> send;
        std::vector<uint8_t> received;
        for (uint64_t wave = 0; wave < waves; ++wave) {
            for (int dst = 0; dst < p; ++dst) {
                const auto n = counts[dst] / waves + (wave < counts[dst] % waves);
                bytes[dst] = n * sizeof(Change);
                offsets[dst+1] = offsets[dst] + n;
            }
            send.resize(offsets.back());
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads_) if(send.size() >= 65536)
            for (int dst = 0; dst < p; ++dst) {
                auto src = cursor[dst];
                for (auto i = offsets[dst]; i < offsets[dst+1]; ++i, ++src)
                    send[i] = {ids[src], reps[src]};
                cursor[dst] = src;
            }
            grid_.route_2d_variable_bytes(bytes, reinterpret_cast<const uint8_t*>(send.data()),
                                          received, threads_);
            // Unique basin ownership makes the destination writes disjoint.
            const auto n = received.size() / sizeof(Change);
            #pragma omp parallel for schedule(static) num_threads(threads_) if(n >= 65536)
            for (size_t i = 0; i < n; ++i) {
                Change x;
                std::memcpy(&x, received.data() + i * sizeof(Change), sizeof(Change));
                direct_[x.id - start_] = x.value;
            }
        }
    }

    std::vector<IdT> sample() override {
        notify_(CascadeOp::Sample,0,0);
        std::vector<IdT> ids;
        sample_ids(ids);
        return ids;
    }
    void advance(bool weighted) override {
        notify_(CascadeOp::Advance,0,weighted);
        compact(weighted);
    }
    uint64_t flatten(bool boundary) override {
        notify_(CascadeOp::Flatten,0,boundary);
        return finish_chain(boundary);
    }
    void boundary_range(uint64_t base, IdT* members, IdT* roots, size_t n) override {
        for (size_t i = 0; i < n; i += window) {
            const size_t m = std::min(window, n-i);
            notify_(CascadeOp::Boundary, m, base+i);
            range(base+i, members+i, m, true, roots+i);
        }
    }
    uint64_t emit_components(PipelineStats& stats, bool last) override {
        notify_(CascadeOp::Emit,0,last);
        return components(stats,last);
    }
    void summarize(PipelineStats& stats) override {
        notify_(CascadeOp::Summary,0,0);
        summarize_shards(grid_, input_, direct_.data(), direct_.size(), stats, threads_);
        if (verbose_)
            std::cerr << "[MPI] Assignment shard on rank 0: " << direct_.size() << " of "
                      << total_size() << " (" << sizeof(IdT) << " bytes/ID)\n";
    }
    void translate(IdT* ids, size_t n) override {
        for (size_t i=0; i<n; i+=window) {
            const size_t m = std::min(window,n-i);
            validate_ids(ids+i, m);
            notify_(CascadeOp::Translate,m,0);
            query(ids+i,ids+i,m,true);
            if (std::find(ids+i,ids+i+m,invalid_seq_id<IdT>()) != ids+i+m)
                throw std::logic_error("Inactive endpoint in a cascade pass");
        }
    }
    void read(const IdT* ids, IdT* out, size_t n) override {
        for (size_t i=0; i<n; i+=window) {
            const size_t m = std::min(window,n-i);
            validate_ids(ids+i, m);
            notify_(CascadeOp::Read,m,0);
            query(ids+i,out+i,m,false);
        }
    }
    void read_range(uint64_t base, IdT* out, size_t n) override {
        for (size_t i=0; i<n; i+=window) {
            const size_t m = std::min(window,n-i);
            notify_(CascadeOp::Range,m,base+i);
            range(base+i,out+i,m);
        }
    }
    void write(const IdT* ids, const IdT* reps, size_t n) override {
        for (size_t i=0; i<n; i+=window) {
            const size_t m = std::min(window,n-i);
            notify_(CascadeOp::Write,m,0);
            patch(ids+i,reps+i,m);
        }
    }
    void serve(CascadeOp op, size_t n, uint64_t arg) {
        PipelineStats stats{};
        std::vector<IdT> ids;
        switch (op) {
        case CascadeOp::Sample: sample_ids(ids); break;
        case CascadeOp::Boundary: range(arg, nullptr, n, true); break;
        case CascadeOp::Translate: query(nullptr,nullptr,0,true); break;
        case CascadeOp::Read: query(nullptr,nullptr,0,false); break;
        case CascadeOp::Write: patch(nullptr,nullptr,0); break;
        case CascadeOp::Range: range(arg,nullptr,n); break;
        case CascadeOp::Advance: compact(arg); break;
        case CascadeOp::Flatten: finish_chain(arg); break;
        case CascadeOp::Emit: components(stats,arg); break;
        case CascadeOp::Summary: summarize_shards(grid_, input_, direct_.data(), direct_.size(), stats, threads_); break;
        }
    }
};

} // namespace yclust::mpi
#endif
