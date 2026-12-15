#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/mpi_grid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace yclust::mpi {

// Direct parents are pass-local ordinals. Every rank enters the same operations
// on its MPI thread. Only rank zero supplies the caller's ID and value arrays.
template<class IdT>
class ParentShards {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>);
    static constexpr int batch_limit = 1 << 20;
    const MpiGrid& grid_;
    uint64_t total_ = 0, base_ = 0, extra_ = 0, first_ = 0;
    std::vector<IdT> parents_;

    static MPI_Datatype datatype() noexcept {
        return sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
    }

    // The first extra_ ranks get one more element. This also handles N < P.
    uint64_t begin(uint64_t rank) const noexcept {
        return rank * base_ + std::min(rank, extra_);
    }

    int owner(uint64_t id) const noexcept {
        const uint64_t split = begin(extra_);
        if (id < split) return static_cast<int>(id / (base_ + 1));
        return static_cast<int>(extra_ + (id - split) / base_);
    }

    static void check_batch(size_t n) {
        if (n > batch_limit) throw std::length_error("Parent shard batch too large");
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

    // Sorted unique requests are contiguous by owner. Replace each completed
    // slice with the replies in the reverse exchange. An owner may be queried
    // by every rank, so cap the total it accepts, not just each sender's count.
    void resolve_remote(std::vector<IdT>& queries) const {
        const int ranks = grid_.size();
        std::vector<int> send(ranks), offsets(ranks), pending(ranks);
        for (const auto id : queries) ++send[owner(id)];
        std::exclusive_scan(send.begin(), send.end(), offsets.begin(), 0);
        MPI_Alltoall(send.data(), 1, MPI_INT, pending.data(), 1, MPI_INT, grid_.comm());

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
            if (peak > batch_limit)
                MPI_Alltoall(recv.data(), 1, MPI_INT, send.data(), 1, MPI_INT, grid_.comm());
            incoming.resize(accepted);
            MPI_Alltoallv(queries.data(), send.data(), offsets.data(), datatype(),
                          incoming.data(), recv.data(), starts.data(), datatype(), grid_.comm());
            for (auto& id : incoming) id = parents_[id - first_];
            MPI_Alltoallv(incoming.data(), recv.data(), starts.data(), datatype(),
                          queries.data(), send.data(), offsets.data(), datatype(), grid_.comm());
            for (int r = 0; r < ranks; ++r) offsets[r] += send[r];
        }
    }

public:
    explicit ParentShards(const MpiGrid& grid) : grid_(grid) {}

    void reset(uint64_t n) {
        if (n && n - 1 > std::numeric_limits<IdT>::max())
            throw std::length_error("Pass exceeds parent ID width");
        total_ = n;
        base_ = n / grid_.size();
        extra_ = n % grid_.size();
        first_ = begin(grid_.rank());
        const uint64_t count = begin(grid_.rank() + 1) - first_;
        if (begin(1) > parents_.max_size())
            throw std::length_error("Parent shard exceeds vector capacity");
        std::vector<IdT>().swap(parents_);
        parents_.resize(static_cast<size_t>(count));
        std::iota(parents_.begin(), parents_.end(), first_);
    }

    size_t local_size() const noexcept { return parents_.size(); }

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
