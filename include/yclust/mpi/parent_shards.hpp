#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/mpi_grid.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

#ifdef __linux__
#include <sys/statvfs.h>
#endif

namespace yclust::mpi {

template<class IdT> class ComponentShards;

// Direct parents are pass-local ordinals. Every rank enters the same operations
// on its MPI thread. Only rank zero supplies the caller's ID and value arrays.
template<class IdT>
class ParentShards {
    // Collective CC rounds write only the owner's slice, then publish it
    // before the coordinator resumes shared-memory label lookups.
    friend class ComponentShards<IdT>;
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>);
    static constexpr int batch_limit = 1 << 20;
    const MpiGrid& grid_;
    uint64_t total_ = 0, base_ = 0, extra_ = 0, first_ = 0;
    // Full Local CC passes follow the input owners. Keep the existing
    // balanced layout for pass-local ordinals in a reduced cascade.
    std::vector<uint64_t> input_cuts_;
    bool floor_cuts_ = false;
    std::vector<IdT> parents_;
    MPI_Win window_ = MPI_WIN_NULL;
    IdT* shared_ = nullptr;

    static MPI_Datatype datatype() noexcept {
        return sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
    }

    uint64_t begin(uint64_t rank) const noexcept {
        if (!input_cuts_.empty()) return input_cuts_[rank];
        return rank * base_ + std::min(rank, extra_);
    }

    int owner(uint64_t id) const noexcept {
        if (!input_cuts_.empty()) {
            // Invert floor(r*N/P) in O(1), even for empty AAStore slices.
            if (floor_cuts_) return static_cast<int>(((id + 1) * grid_.size() - 1) / total_);
            // FASTA byte ranges and existing disk shards can be uneven.
            return static_cast<int>(std::upper_bound(input_cuts_.begin(), input_cuts_.end(), id)
                                    - input_cuts_.begin() - 1);
        }
        const uint64_t split = begin(extra_);
        if (id < split) return static_cast<int>(id / (base_ + 1));
        return static_cast<int>(extra_ + (id - split) / base_);
    }

    static void check_batch(size_t n) {
        if (n > batch_limit) throw std::length_error("Parent shard batch too large");
    }

    // A successful shared mapping can still fault on first touch when the
    // backing tmpfs is full. Leave space for MPI control and alignment pages.
    bool has_shared_space() const noexcept {
#ifdef __linux__
        struct statvfs fs{};
        if (::statvfs("/dev/shm", &fs) != 0 || !fs.f_frsize) return false;
        const uint64_t bytes = total_ * sizeof(IdT);
        const uint64_t reserve = (1ULL << 20) + 4096ULL * grid_.size() + bytes / 16;
        return (bytes + reserve - 1) / fs.f_frsize < fs.f_bavail;
#else
        return true;
#endif
    }

    // Called collectively, also when unwinding after the worker Fail command.
    // The passive-target epoch spans the lifetime of the published mapping.
    void release_window() noexcept {
        if (window_ == MPI_WIN_NULL) return;
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized) {
            MPI_Win_sync(window_);
            MPI_Barrier(grid_.shm_comm());
            MPI_Win_unlock_all(window_);
            MPI_Win_free(&window_);
        }
        window_ = MPI_WIN_NULL;
        shared_ = nullptr;
    }

    void publish() const {
        MPI_Win_sync(window_);
        MPI_Barrier(grid_.shm_comm());
        MPI_Win_sync(window_);
    }

    bool try_shared(size_t count) {
        if (!total_ || grid_.shm_size() != grid_.size() ||
            total_ > std::numeric_limits<MPI_Aint>::max() / sizeof(IdT) ||
            total_ > std::numeric_limits<std::ptrdiff_t>::max() / sizeof(IdT))
            return false;
        if (grid_.allreduce_max_u64(!has_shared_space())) return false;

        // Keep allocation errors local to this operation. Default MPI shared
        // allocation requests contiguous segments in communicator rank order.
        MPI_Comm allocation = MPI_COMM_NULL;
        MPI_Comm_dup(grid_.shm_comm(), &allocation);
        MPI_Comm_set_errhandler(allocation, MPI_ERRORS_RETURN);
        MPI_Win candidate = MPI_WIN_NULL;
        void* mine = nullptr;
        const int rc = MPI_Win_allocate_shared(static_cast<MPI_Aint>(count * sizeof(IdT)),
            sizeof(IdT), MPI_INFO_NULL, allocation, &mine, &candidate);
        MPI_Comm_free(&allocation);
        if (grid_.allreduce_max_u64(rc != MPI_SUCCESS || candidate == MPI_WIN_NULL))
            return false;

        MPI_Win_set_errhandler(candidate, MPI_ERRORS_RETURN);
        int *model = nullptr, found = 0;
        bool usable = MPI_Win_get_attr(candidate, MPI_WIN_MODEL, &model, &found) == MPI_SUCCESS &&
                      found && model && *model == MPI_WIN_UNIFIED;
        IdT* base = nullptr;
        for (int r = 0; usable && r < grid_.size(); ++r) {
            const uint64_t offset = begin(r);
            if (offset == total_) break;  // Empty trailing ranks can have null bases.
            MPI_Aint bytes = 0;
            int unit = 0;
            void* peer = nullptr;
            const int status = MPI_Win_shared_query(candidate, r, &bytes, &unit, &peer);
            if (!r) base = static_cast<IdT*>(peer);
            const auto addr = reinterpret_cast<uintptr_t>(peer);
            const auto origin = reinterpret_cast<uintptr_t>(base);
            usable = status == MPI_SUCCESS && grid_.shm_to_world_rank(r) == r && peer &&
                     (r != grid_.rank() || peer == mine) && unit == sizeof(IdT) &&
                     bytes == static_cast<MPI_Aint>((begin(r + 1) - offset) * sizeof(IdT)) &&
                     addr % alignof(IdT) == 0 && addr >= origin && addr - origin == offset * sizeof(IdT);
        }
        if (grid_.allreduce_max_u64(!usable)) {
            MPI_Win_free(&candidate);
            return false;
        }
        const bool locked = MPI_Win_lock_all(MPI_MODE_NOCHECK, candidate) == MPI_SUCCESS;
        if (grid_.allreduce_max_u64(!locked)) {
            if (locked) MPI_Win_unlock_all(candidate);
            MPI_Win_free(&candidate);
            return false;
        }
        window_ = candidate;
        shared_ = base;
        // First touch each local segment on its owner, including rank zero.
        #pragma omp parallel for schedule(static) if(count >= 65536)
        for (size_t i = 0; i < count; ++i) shared_[first_ + i] = static_cast<IdT>(first_ + i);
        publish();
        return true;
    }

    uint64_t flatten_shared() {
        const size_t count = local_size();
        std::unique_ptr<IdT[]> next(count ? new (std::nothrow) IdT[count] : nullptr);
        // Rank zero may have modified arbitrary remote parents directly since
        // the preceding command. Publish them before the first snapshot read.
        MPI_Win_sync(window_);
        if (grid_.allreduce_max_u64(count && !next))
            throw std::length_error("Cannot allocate parent shard scratch");
        MPI_Win_sync(window_);
        IdT* local = shared_ + first_;
        for (int step = 0; step <= std::numeric_limits<IdT>::digits; ++step) {
            uint64_t changed = 0, roots = 0;
            #pragma omp parallel for schedule(static) reduction(+:changed,roots) if(count >= 65536)
            for (size_t i = 0; i < count; ++i) {
                const IdT p = local[i];
                const IdT gp = shared_[p];
                next[i] = gp;
                roots += p == first_ + i;
                changed += gp != p;
            }
            // Every reader must finish before any owner overwrites its slice.
            // Reduce the count with this rendezvous to avoid a second round.
            const uint64_t send[2] = {changed, roots};
            uint64_t total[2]{};
            MPI_Win_sync(window_);
            MPI_Allreduce(send, total, 2, MPI_UINT64_T, MPI_SUM, grid_.comm());
            MPI_Win_sync(window_);
            if (!total[0]) return total[1];
            if (changed) std::copy_n(next.get(), count, local);
            publish();
        }
        throw std::logic_error("Shared parent pointer jumping did not converge");
    }

    // A write sends (id, value) pairs. A read sends one id per slot, including
    // repeated ids, and keeps a permutation for the replies on rank zero.
    template<bool Write>
    void transfer(const IdT* ids, IdT* out, const IdT* in, size_t n) {
        check_batch(n);
        if (!n) return;
        constexpr int stride = Write ? 2 : 1;
        const bool root = grid_.rank() == 0;
        const int ranks = grid_.size();
        if (shared_) {
            // Only the coordinator touches the mapping between flatten calls.
            // Keep collective error reporting for callers using the batch API.
            int valid = 1;
            if (root) {
                valid = ids && (Write ? in : out);
                for (size_t i = 0; valid && i < n; ++i)
                    valid = ids[i] < total_ && (!Write || in[i] < total_);
            }
            MPI_Bcast(&valid, 1, MPI_INT, 0, grid_.comm());
            if (!valid) throw std::out_of_range("Invalid parent shard request");
            if (root) {
                for (size_t i = 0; i < n; ++i) {
                    if constexpr (Write) shared_[ids[i]] = in[i];
                    else out[i] = shared_[ids[i]];
                }
            }
            return;
        }
        std::vector<int> counts, starts, slots;
        std::vector<IdT> packed;
        if (root) {
            counts.resize(ranks);
            bool valid = ids && (Write ? in : out);
            for (size_t i = 0; valid && i < n; ++i) {
                valid = ids[i] < total_ && (!Write || in[i] < total_);
                if (valid) counts[owner(ids[i])] += stride;
            }
            if (!valid) {
                // Signal an invalid request before any rank enters Scatterv.
                std::fill(counts.begin(), counts.end(), -1);
            } else {
                starts.resize(ranks);
                std::exclusive_scan(counts.begin(), counts.end(), starts.begin(), 0);
                auto cursor = starts;
                packed.resize(stride * n);
                if constexpr (!Write) slots.resize(n);
                for (size_t i = 0; i < n; ++i) {
                    int& pos = cursor[owner(ids[i])];
                    if constexpr (!Write) slots[i] = pos;
                    packed[pos++] = ids[i];
                    if constexpr (Write) packed[pos++] = in[i];
                }
            }
        }

        int words = 0;
        MPI_Scatter(counts.data(), 1, MPI_INT, &words, 1, MPI_INT, 0, grid_.comm());
        if (words < 0) throw std::out_of_range("Invalid parent shard request");
        std::vector<IdT> local(words);
        MPI_Scatterv(packed.data(), counts.data(), starts.data(), datatype(),
                     local.data(), words, datatype(), 0, grid_.comm());
        if constexpr (Write) {
            for (int i = 0; i < words; i += 2)
                parents_[local[i] - first_] = local[i + 1];
        } else {
            for (auto& id : local) id = parents_[id - first_];
            MPI_Gatherv(local.data(), words, datatype(), packed.data(), counts.data(),
                        starts.data(), datatype(), 0, grid_.comm());
            if (root)
                for (size_t i = 0; i < n; ++i) out[i] = packed[slots[i]];
        }
    }

    // Requests are contiguous by owner. Replace each completed slice with
    // the replies in the reverse exchange. Cap each owner's total intake
    // even if every rank sends a full batch to that one owner.
    void exchange_labels(IdT* queries, std::vector<int>& send, int threads) const {
        const int ranks = grid_.size();
        std::vector<int> offsets(ranks), pending(ranks);
        std::exclusive_scan(send.begin(), send.end(), offsets.begin(), 0);
        {
            auto call = grid_.metrics().mpi(ranks);
            MPI_Alltoall(send.data(), 1, MPI_INT, pending.data(), 1, MPI_INT, grid_.comm());
        }

        const uint64_t peak = grid_.allreduce_max_u64(
            std::accumulate(pending.begin(), pending.end(), uint64_t{0}));
        std::vector<int> recv(ranks), starts(ranks);
        std::vector<IdT> incoming;
        for (uint64_t offset = 0; offset < peak; offset += batch_limit) {
            int accepted = 0;
            for (int r = 0; r < ranks; ++r) {
                starts[r] = accepted;
                recv[r] = std::min(pending[r], batch_limit - accepted);
                pending[r] -= recv[r];
                accepted += recv[r];
            }
            // In the usual single-round case all send counts are already known.
            if (peak > batch_limit) {
                auto call = grid_.metrics().mpi(ranks);
                MPI_Alltoall(recv.data(), 1, MPI_INT, send.data(), 1, MPI_INT, grid_.comm());
            }
            incoming.resize(accepted);
            {
                auto call = grid_.metrics().mpi();
                MPI_Alltoallv(queries, send.data(), offsets.data(), datatype(),
                              incoming.data(), recv.data(), starts.data(), datatype(), grid_.comm());
            }
            if (threads > 1 && accepted >= 16384) {
                const int nt = std::min(threads, (accepted + 4095) / 4096);
                #pragma omp parallel for schedule(static) num_threads(nt)
                for (int i = 0; i < accepted; ++i) incoming[i] = parents_[incoming[i] - first_];
            } else {
                for (auto& id : incoming) id = parents_[id - first_];
            }
            {
                auto call = grid_.metrics().mpi();
                MPI_Alltoallv(incoming.data(), recv.data(), starts.data(), datatype(),
                              queries, send.data(), offsets.data(), datatype(), grid_.comm());
            }
            for (int r = 0; r < ranks; ++r) offsets[r] += send[r];
        }
    }

    void resolve_remote(std::vector<IdT>& queries, int threads = 1) const {
        std::vector<int> send(grid_.size());
        for (const auto id : queries) ++send[owner(id)];
        exchange_labels(queries.data(), send, threads);
    }

    // A flat lookup needs exactly one hop. At bucket formation each sketch
    // contributes its sub-ID at most once, before any pivot gets duplicated
    // by bucket slicing. Group by owner instead of sorting all IDs. Even if
    // a caller supplies duplicates, each query has a separate reply slot.
    void resolve_flat(std::vector<IdT>& labels, int threads, uint64_t peak) const {
        const int ranks = grid_.size();
        const size_t capacity = std::min<size_t>(labels.size(), batch_limit);
        std::vector<IdT> queries(capacity);
        std::vector<uint32_t> slots(capacity);
        std::vector<int> send(ranks);
        const size_t stride = (size_t(ranks) + 15) & ~size_t{15};
        // Limit histogram scratch to one batch of counters for large grids.
        const int max_tiles = std::max(1, std::min(threads, int(batch_limit / stride)));
        std::vector<int> cursor;
        for (size_t start = 0; start < peak; start += batch_limit) {
            const size_t n = start < labels.size() ? std::min(capacity, labels.size()-start) : 0;
            const int tiles = std::min(max_tiles, std::max(1, int((n + 8191) / 8192)));
            cursor.assign(stride * tiles, 0);
            #pragma omp parallel for schedule(static) num_threads(tiles) if(tiles > 1)
            for (int t = 0; t < tiles; ++t) {
                auto* hist = cursor.data() + t * stride;
                for (size_t i = n*t/tiles; i < n*(t+1)/tiles; ++i) {
                    const IdT id = labels[start+i];
                    if (id < first_ || id-first_ >= parents_.size()) ++hist[owner(id)];
                }
            }
            int total = 0;
            for (int r = 0; r < ranks; ++r) {
                const int first = total;
                for (int t = 0; t < tiles; ++t) {
                    auto& p = cursor[t*stride+r];
                    const int count = p;
                    p = total;
                    total += count;
                }
                send[r] = total - first;
            }
            #pragma omp parallel for schedule(static) num_threads(tiles) if(tiles > 1)
            for (int t = 0; t < tiles; ++t) {
                auto* pos = cursor.data() + t * stride;
                for (size_t i = n*t/tiles; i < n*(t+1)/tiles; ++i) {
                    auto& id = labels[start+i];
                    if (id >= first_ && id-first_ < parents_.size()) {
                        id = parents_[id-first_];
                    } else {
                        const int k = pos[owner(id)]++;
                        queries[k] = id;
                        slots[k] = static_cast<uint32_t>(i);
                    }
                }
            }
            if (!grid_.allreduce_max_u64(total)) continue;
            exchange_labels(queries.data(), send, threads);
            #pragma omp parallel for schedule(static) num_threads(tiles) if(tiles > 1)
            for (int i = 0; i < total; ++i) labels[start+slots[i]] = queries[i];
        }
    }

public:
    explicit ParentShards(const MpiGrid& grid) : grid_(grid) {}
    ParentShards(const ParentShards&) = delete;
    ParentShards& operator=(const ParentShards&) = delete;
    ~ParentShards() { release_window(); }

    bool shared() const noexcept { return shared_ != nullptr; }
    // Valid through the next collective reset. Only rank zero may access the
    // mapping outside collective reset, CC and flatten operations.
    IdT* shared_data() noexcept { return shared_; }

    void reset(uint64_t n, bool allow_shared = true,
               const std::vector<uint64_t>& input_cuts = {}) {
        if (n && n - 1 > std::numeric_limits<IdT>::max())
            throw std::length_error("Pass exceeds parent ID width");
        release_window();
        total_ = n;
        base_ = n / grid_.size();
        extra_ = n % grid_.size();
        input_cuts_.clear();
        floor_cuts_ = false;
        uint64_t largest = begin(1);
        if (!input_cuts.empty()) {
            const uint64_t p = grid_.size();
            if (input_cuts.size() != p + 1 || input_cuts.front() || input_cuts.back() != n ||
                !std::is_sorted(input_cuts.begin(), input_cuts.end()))
                throw std::invalid_argument("Invalid input cuts for distributed parents");
            // Check the multiplication bound before enabling the fast inverse.
            floor_cuts_ = n <= std::numeric_limits<uint64_t>::max() / p;
            for (uint64_t r = 1; r <= p; ++r) {
                largest = std::max(largest, input_cuts[r] - input_cuts[r-1]);
                floor_cuts_ = floor_cuts_ && input_cuts[r] == r * n / p;
            }
            input_cuts_ = input_cuts;
        }
        first_ = begin(grid_.rank());
        const uint64_t count = begin(grid_.rank() + 1) - first_;
        if (largest > parents_.max_size())
            throw std::length_error("Parent shard exceeds vector capacity");
        std::vector<IdT>().swap(parents_);
        if (allow_shared && input_cuts_.empty() && try_shared(static_cast<size_t>(count))) return;
        parents_.resize(static_cast<size_t>(count));
        std::iota(parents_.begin(), parents_.end(), first_);
    }

    size_t local_size() const noexcept {
        return static_cast<size_t>(begin(grid_.rank() + 1) - first_);
    }
    uint64_t begin_id(int rank) const noexcept { return begin(rank); }
    int owner_of(IdT id) const noexcept { return owner(id); }
    const IdT* local_data() const noexcept { return shared_ ? shared_ + first_ : parents_.data(); }

    // Collective read-only walk for independently routed LSH buckets.
    // No writer is active between the start and end of a wave. Empty ranks
    // continue serving requests. resolve_remote expects IDs in owner order.
    void resolve_labels(std::vector<IdT>& labels, bool flat, int threads, bool parallel_buckets = false) const {
        if (shared_) {
            #pragma omp parallel for schedule(static) num_threads(threads) if(labels.size() >= 16384)
            for (size_t i = 0; i < labels.size(); ++i) {
                IdT id = labels[i];
                if (flat) id = shared_[id];
                else while (shared_[id] != id) id = shared_[id];
                labels[i] = id;
            }
            return;
        }
        struct Ref { IdT id; uint32_t slot; };
        std::vector<Ref> refs;
        std::vector<IdT> queries;
        std::vector<uint32_t> walk;
        const auto peak = grid_.allreduce_max_u64(labels.size());
        if (parallel_buckets && flat) return resolve_flat(labels, threads, peak);
        for (size_t start = 0; start < peak; start += batch_limit) {
            const auto count = start < labels.size() ? std::min<size_t>(batch_limit, labels.size()-start) : 0;
            walk.resize(count);
            std::iota(walk.begin(), walk.end(), 0u);
            for (;;) {
                refs.clear();
                for (const auto slot : walk) {
                    auto& id = labels[start + slot];
                    if (flat && id >= first_ && id - first_ < parents_.size()) {
                        id = parents_[id-first_];
                        continue;
                    }
                    while (id >= first_ && id - first_ < parents_.size()) {
                        const IdT p = parents_[id-first_];
                        if (p == id) break;
                        id = p;
                    }
                    if (id < first_ || id - first_ >= parents_.size()) {
                        refs.push_back({id, slot});
                    }
                }
                if (!grid_.allreduce_max_u64(refs.size())) break;
                // Multi-hop walks can coalesce on the same remote parent.
                // Retain one query per distinct ID even on the parallel path.
                if (parallel_buckets && threads > 1 && refs.size() >= 65536)
                    ips2ra::parallel::sort(refs.begin(), refs.end(), [](const Ref& r) { return r.id; }, threads);
                else
                    std::sort(refs.begin(), refs.end(), [](const Ref& a, const Ref& b) { return a.id < b.id; });
                queries.clear();
                for (const auto& r : refs)
                    if (queries.empty() || queries.back() != r.id) queries.push_back(r.id);
                resolve_remote(queries, parallel_buckets ? threads : 1);
                walk.clear();
                size_t k = 0;
                for (size_t i = 0; i < refs.size(); ++i) {
                    const auto r = refs[i];
                    if (i && r.id != refs[i-1].id) ++k;
                    labels[start+r.slot] = queries[k];
                    if (!flat && queries[k] != r.id) walk.push_back(r.slot);
                }
                if (flat) break;
            }
        }
    }

    void read(const IdT* ids, IdT* values, size_t n) {
        transfer<false>(ids, values, nullptr, n);
    }

    // The caller has already resolved the order of updates to each unique ID.
    void write(const IdT* ids, const IdT* values, size_t n) {
        transfer<true>(ids, nullptr, values, n);
    }

    void read_range(uint64_t start, IdT* values, size_t n) {
        check_batch(n);
        if (start > total_ || n > total_ - start)
            throw std::out_of_range("Parent range exceeds pass");
        if (!n) return;
        if (shared_) {
            if (!grid_.rank()) std::copy_n(shared_ + start, n, values);
            return;
        }
        const uint64_t end = start + n;
        std::vector<int> counts, offsets;
        if (!grid_.rank()) {
            counts.resize(grid_.size());
            offsets.resize(grid_.size());
            for (int r = 0; r < grid_.size(); ++r) {
                const uint64_t lo = std::clamp(begin(r), start, end);
                const uint64_t hi = std::clamp(begin(r + 1), start, end);
                counts[r] = static_cast<int>(hi - lo);
                offsets[r] = static_cast<int>(lo - start);
            }
        }
        const uint64_t lo = std::max(first_, start);
        const uint64_t hi = std::min(begin(grid_.rank() + 1), end);
        const int count = hi > lo ? static_cast<int>(hi - lo) : 0;
        const IdT* data = count ? parents_.data() + (lo - first_) : nullptr;
        MPI_Gatherv(data, count, datatype(), values, counts.data(), offsets.data(),
                    datatype(), 0, grid_.comm());
    }

    // At the round boundary only, replace p[i] with p[p[i]] using the same
    // immutable snapshot on every rank. Owners with no outgoing requests still
    // answer other ranks until the last shard has exhausted its local batch.
    uint64_t flatten_and_count() {
        if (!total_) return 0;
        if (shared_) return flatten_shared();
        struct Ref { IdT parent; size_t index; };
        constexpr size_t block = 1u << 17;
        const uint64_t end = first_ + parents_.size();
        std::vector<IdT> next(parents_.size()), queries;
        std::vector<Ref> refs;
        uint64_t roots = 0;
        for (int step = 0; step <= std::numeric_limits<IdT>::digits; ++step) {
            bool changed = false;
            size_t i = 0;
            for (;;) {
                refs.clear();
                for (; i < parents_.size() && refs.size() < block; ++i) {
                    const IdT p = parents_[i];
                    if (p == first_ + i) {
                        if (!step) ++roots;
                        next[i] = p;
                    } else if (p >= first_ && p < end) {
                        next[i] = parents_[p - first_];
                        changed |= next[i] != p;
                    } else {
                        refs.push_back({p, i});
                    }
                }
                if (!grid_.allreduce_max_u64(refs.size())) break;
                std::sort(refs.begin(), refs.end(),
                          [](const Ref& a, const Ref& b) { return a.parent < b.parent; });
                queries.clear();
                for (const auto& ref : refs)
                    if (queries.empty() || queries.back() != ref.parent)
                        queries.push_back(ref.parent);
                resolve_remote(queries);
                size_t k = 0;
                for (size_t j = 0; j < refs.size(); ++j) {
                    if (j && refs[j].parent != refs[j - 1].parent) ++k;
                    next[refs[j].index] = queries[k];
                    changed |= queries[k] != refs[j].parent;
                }
            }
            if (!grid_.allreduce_max_u64(changed))
                return grid_.allreduce_sum_u64(roots);
            parents_.swap(next);
        }
        throw std::logic_error("Parent pointer jumping did not converge");
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
