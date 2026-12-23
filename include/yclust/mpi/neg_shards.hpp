#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/edge_validator.hpp"
#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/checked_io.hpp"

#include <limits>
#include <optional>

#ifdef __linux__
#include <sys/statvfs.h>
#endif

namespace yclust::mpi {

// Filtering is read-only for one logical wave. The coordinator keeps the live
// caches, including direct-map evictions and the SW updates from earlier waves.
// Only the coordinator commits writes, after collecting the ordered updates.
template<class IdT>
class NegShards {
    using Item = BucketItemT<IdT>;
    using Hits = NegativeCacheSnapshot::Hits;
    const MpiGrid& grid_;
    NegativePairCache* pairs_ = nullptr;
    RootPairNegCache* roots_ = nullptr;
    std::optional<NegativePairCache> pair_view_;
    std::optional<RootPairNegCache> root_view_;
    Hits pair_hits_, root_hits_;
    MPI_Win window_ = MPI_WIN_NULL;
    uint64_t* shared_ = nullptr;
    size_t capacity_ = 0;

    void release_window() noexcept {
        if (window_ == MPI_WIN_NULL) return;
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized) {
            MPI_Win_unlock_all(window_);
            MPI_Win_free(&window_);
        }
        shared_ = nullptr;
        capacity_ = 0;
        window_ = MPI_WIN_NULL;
    }

    // Use a single shared, immutable copy for all workers on the same node.
    // On a tight tmpfs a successful allocation can still fault on first touch.
    bool share(size_t slots) {
        if (grid_.shm_size() != grid_.size()) return false;
        if (capacity_ >= slots) {
            // An eager broadcast can finish on rank zero while a worker is
            // still reading the previous wave. Drain readers before reuse.
            MPI_Win_sync(window_);
            MPI_Barrier(grid_.shm_comm());
            return true;
        }
        release_window();
        if (slots > std::numeric_limits<MPI_Aint>::max() / sizeof(uint64_t)) return false;
        const auto bytes = static_cast<MPI_Aint>(slots * sizeof(uint64_t));
#ifdef __linux__
        struct statvfs fs{};
        const uint64_t reserve = (1ULL << 20) + 4096ULL * grid_.size() + bytes / 16;
        const bool enough = ::statvfs("/dev/shm", &fs) == 0 && fs.f_frsize &&
                            (bytes + reserve - 1) / fs.f_frsize < fs.f_bavail;
        if (grid_.allreduce_max_u64(!enough)) return false;
#endif
        MPI_Comm allocation = MPI_COMM_NULL;
        MPI_Comm_dup(grid_.shm_comm(), &allocation);
        MPI_Comm_set_errhandler(allocation, MPI_ERRORS_RETURN);
        void* mine = nullptr;
        const int rc = MPI_Win_allocate_shared(grid_.rank() ? 0 : bytes, sizeof(uint64_t),
                                               MPI_INFO_NULL, allocation, &mine, &window_);
        MPI_Comm_free(&allocation);
        if (grid_.allreduce_max_u64(rc != MPI_SUCCESS || window_ == MPI_WIN_NULL)) {
            window_ = MPI_WIN_NULL;
            return false;
        }
        MPI_Win_set_errhandler(window_, MPI_ERRORS_RETURN);
        int *model = nullptr, found = 0, unit = 0;
        MPI_Aint extent = 0;
        void* peer = nullptr;
        const bool usable =
            MPI_Win_get_attr(window_, MPI_WIN_MODEL, &model, &found) == MPI_SUCCESS &&
            found && model && *model == MPI_WIN_UNIFIED &&
            MPI_Win_shared_query(window_, grid_.world_to_shm_rank(0), &extent, &unit, &peer) == MPI_SUCCESS &&
            extent == bytes && unit == sizeof(uint64_t) && peer &&
            reinterpret_cast<uintptr_t>(peer) % alignof(uint64_t) == 0;
        const bool locked = usable && MPI_Win_lock_all(MPI_MODE_NOCHECK, window_) == MPI_SUCCESS;
        if (grid_.allreduce_max_u64(!locked)) {
            if (locked) MPI_Win_unlock_all(window_);
            MPI_Win_free(&window_);
            window_ = MPI_WIN_NULL;
            return false;
        }
        shared_ = static_cast<uint64_t*>(peer);
        capacity_ = slots;
        return true;
    }

    // Conservatively visit every possible exact-position cache read. Reuse
    // the validator's selection and ordering. Condensation and probe limits
    // can skip additional pairs but depend on earlier cache answers.
    struct Cursor {
        size_t span = 0, i = 0, j = 1;
        std::vector<Item> reps;
        std::vector<IdT> roots;

        void next(const std::vector<Item>& items, const std::vector<RangeSpan>& spans,
                  const SimilarityProfile& prof, const SeqProvider& provider,
                  bool pair_cache, bool root_cache, size_t limit, std::vector<uint64_t>& keys) {
            const AnchorEdgeValidatorT<IdT> validator(prof, provider);
            const CoverageMode mode = prof.cluster_mode == ClusterMode::ConnectedComponent
                                          ? prof.cov_mode : CoverageMode::Bidirectional;
            while (keys.size() < limit) {
                if (i >= reps.size()) {
                    if (span == spans.size()) return;
                    const auto& s = spans[span++];
                    if (s.offset > items.size() || s.length > items.size() - s.offset)
                        throw std::out_of_range("Negative cache bucket outside local items");
                    if (s.length <= 1 || !validator.select_representatives(
                            items.data() + s.offset, s.length, reps, roots)) {
                        reps.clear();
                        continue;
                    }
                    i = 0;
                    j = 1;
                }
                const auto& a = reps[i];
                const auto la = a.length(provider);
                const auto slack = static_cast<uint32_t>(prof.max_indel_ratio * static_cast<float>(la)) + 4u;
                while (a.pos16 < PackedSketch::kPosOverflow && j < reps.size()) {
                    const auto& b = reps[j++];
                    if (a.prior_root == b.prior_root || b.pos16 >= PackedSketch::kPosOverflow) continue;
                    const auto lb = b.length(provider);
                    if (!pass_length_gate(la, lb, prof.coverage, mode)) break;
                    if (!pass_geometric_overhang(la, a.pos16, lb, b.pos16, prof.coverage, slack, mode))
                        continue;
                    const auto diag = static_cast<int32_t>(a.pos16) - static_cast<int32_t>(b.pos16);
                    if (pair_cache) keys.push_back(NegativePairCache::query_key(a.seq_id, b.seq_id, diag));
                    if (root_cache) keys.push_back(RootPairNegCache::query_key(
                        roots[a.prior_root], roots[b.prior_root], diag));
                    if (keys.size() == limit) return;
                }
                ++i;
                j = i + 1;
            }
        }
    };

    // Each key encodes both slot and expected fingerprint. Reply with one byte
    // per key (pair match or exact matching root count). Misses need no worker
    // storage. Hit storage is bounded by the number of distinct cache slots.
    void query(const std::vector<Item>& items, const std::vector<RangeSpan>& spans,
               const SimilarityProfile& prof, const SeqProvider& provider) {
        const int stride = int(pairs_ != nullptr) + int(roots_ != nullptr);
        const int limit = std::max(1, (1 << 20) / grid_.size() / stride) * stride;
        Cursor cursor;
        std::vector<int> counts, offsets;
        std::vector<uint64_t> keys, incoming;
        std::vector<uint8_t> reply, answers;
        for (;;) {
            checked_io(grid_.comm(), [&] {
                if (grid_.rank() == 0) {
                    counts.resize(grid_.size());
                    offsets.resize(grid_.size());
                    return;
                }
                for (size_t k = 0; k < keys.size();) {
                    if (pairs_) {
                        if (reply[k]) pair_hits_.insert(pairs_->entry_for_key(keys[k]));
                        ++k;
                    }
                    if (roots_) {
                        if (reply[k]) {
                            const auto [slot, tag] = roots_->entry_for_key(keys[k]);
                            root_hits_.emplace(slot, (tag << 8) | reply[k]);
                        }
                        ++k;
                    }
                }
                keys.clear();
                cursor.next(items, spans, prof, provider, pairs_, roots_, limit, keys);
                reply.resize(keys.size());
            });
            const auto total = grid_.allreduce_sum_u64(keys.size());
            if (!total) return;
            const auto n = static_cast<int>(keys.size());
            {
                auto call = grid_.metrics().mpi();
                MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, grid_.comm());
            }
            checked_io(grid_.comm(), [&] {
                if (grid_.rank()) return;
                for (int r = 1; r < grid_.size(); ++r)
                    offsets[r] = offsets[r-1] + counts[r-1];
                incoming.resize(total);
                answers.resize(total);
            });
            {
                auto call = grid_.metrics().mpi();
                MPI_Gatherv(keys.data(), n, MPI_UINT64_T, incoming.data(), counts.data(), offsets.data(),
                            MPI_UINT64_T, 0, grid_.comm());
            }
            if (!grid_.rank()) {
                #pragma omp parallel for schedule(static) if(total >= 65536)
                for (size_t first = 0; first < total; first += stride) {
                    size_t k = first;
                    if (pairs_) {
                        const auto [slot, fp] = pairs_->entry_for_key(incoming[k]);
                        answers[k++] = pairs_->load_entry(slot) == fp;
                    }
                    if (roots_) {
                        const auto [slot, tag] = roots_->entry_for_key(incoming[k]);
                        const auto cur = roots_->load_entry(slot);
                        answers[k] = (cur >> 8) == tag ? static_cast<uint8_t>(cur) : 0;
                    }
                }
            }
            {
                auto call = grid_.metrics().mpi();
                MPI_Scatterv(answers.data(), counts.data(), offsets.data(), MPI_UINT8_T,
                             reply.data(), n, MPI_UINT8_T, 0, grid_.comm());
            }
        }
    }

public:
    explicit NegShards(const MpiGrid& grid) : grid_(grid) {}
    NegShards(const NegShards&) = delete;
    NegShards& operator=(const NegShards&) = delete;
    ~NegShards() { release_window(); }

    NegativePairCache* pairs() const noexcept { return pairs_; }
    RootPairNegCache* roots() const noexcept { return roots_; }

    void prepare(const std::vector<Item>& items, const std::vector<RangeSpan>& spans,
                 const SimilarityProfile& prof, const SeqProvider& provider,
                 NegativePairCache* neg, RootPairNegCache* root_neg) {
        pairs_ = neg;
        roots_ = root_neg;
        if (grid_.size() == 1) return;
        int logs[2] = {neg ? static_cast<int>(neg->log2_slots()) : -1,
                       root_neg ? static_cast<int>(root_neg->log2_slots()) : -1};
        {
            auto call = grid_.metrics().mpi();
            MPI_Bcast(logs, 2, MPI_INT, 0, grid_.comm());
        }
        pair_view_.reset();
        root_view_.reset();
        pair_hits_.clear();
        root_hits_.clear();
        const size_t np = logs[0] < 0 ? 0 : size_t{1} << logs[0];
        const size_t nr = logs[1] < 0 ? 0 : size_t{1} << logs[1];
        if (!np && !nr) {
            release_window();
            return;
        }
        const bool local = share(np + nr);
        if (grid_.rank()) {
            pairs_ = np ? &pair_view_.emplace(logs[0], NegativeCacheSnapshot{
                local ? shared_ : nullptr, &pair_hits_}) : nullptr;
            roots_ = nr ? &root_view_.emplace(logs[1], NegativeCacheSnapshot{
                local ? shared_ + np : nullptr, &root_hits_}) : nullptr;
        }
        if (!local) {
            query(items, spans, prof, provider);
            return;
        }
        if (!grid_.rank()) {
            #pragma omp parallel for schedule(static) if(np + nr >= 65536)
            for (size_t s = 0; s < np + nr; ++s)
                shared_[s] = s < np ? neg->load_entry(s) : root_neg->load_entry(s - np);
        }
        MPI_Win_sync(window_);
        MPI_Barrier(grid_.shm_comm());
        MPI_Win_sync(window_);
    }
};

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
