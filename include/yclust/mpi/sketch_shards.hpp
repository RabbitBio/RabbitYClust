#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/pipeline.hpp"
#include "yclust/engine/minhash_sort.hpp"
#include "yclust/engine/sketch_round.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/ordinal_source.hpp"
#include "yclust/sketch/khf_sketcher.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <omp.h>
#include <optional>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <vector>
#include <unistd.h>

namespace yclust::mpi {

// Input owners sketch only their local records. A second ownership layout
// partitions each logical radix interval by hash, so rank order is key order.
// Parent-dependent pruning must wait until a complete bucket has arrived.
template<class IdT>
class SketchShards {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>);
public:
    struct Entry {
        uint64_t key;
        IdT sub, real;
        uint32_t length;
        uint16_t pos;
    };

    SketchShards(const MpiGrid& grid, const OrdinalSource& source, const PipelineOptions& opts)
        : grid_(grid), input_(source.input_shards()), push_(source.bucket_push()), opts_(opts),
          threads_(static_cast<int>(std::max<size_t>(1, opts.threads))) {}
    ~SketchShards() { close_spill(); }
    SketchShards(const SketchShards&) = delete;
    SketchShards& operator=(const SketchShards&) = delete;

    uint64_t local_rows() const noexcept { return rows_; }
    double seconds() const noexcept { return seconds_; }
    bool subset() const noexcept { return subset_; }
    const std::vector<uint64_t>& active_offsets() const noexcept { return active_offsets_; }
    const std::vector<uint32_t>& local_lengths() const noexcept { return lengths_; }

    void clear() noexcept {
        if (push_) push_->clear();
        close_spill();
        sketcher_.reset();
        blacklist_ = {};
        active_ = nullptr;
        subset_ = false;
        std::vector<IdT>().swap(scattered_);
        std::vector<uint64_t>().swap(active_offsets_);
        std::vector<uint32_t>().swap(lengths_);
        std::vector<uint32_t>().swap(index_);
        std::vector<PackedSketch>().swap(columns_);
        std::vector<Slot>().swap(ordered_);
        block_ = indexed_ = UINT32_MAX;
        rows_ = chunks_ = 0;
        seconds_ = 0;
    }

    void begin(const SimilarityProfile& prof, const std::vector<IdT>* active, uint64_t n,
               uint32_t columns, uint32_t band, uint32_t radix_bits,
               bool streamed, bool row_spill, bool use_blacklist, bool local_active = false) {
        clear();
        if (!band || radix_bits > 11 || (row_spill && (!streamed || band != 1)) ||
            input_.global_num_sequences() > std::numeric_limits<IdT>::max())
            throw CollectiveValidationError("Invalid distributed sketch plan");
        profile_ = prof;
        total_ = n;
        band_ = band;
        parts_ = 1u << radix_bits;
        shift_ = 48u - radix_bits;
        streamed_ = streamed;
        distribute_active(active, local_active);
        chunks_ = (rows_ + chunk - 1) / chunk;
        // Keep the global streamed schedule even when this shard fits in RAM.
        const uint64_t budget = opts_.memory_limit_bytes
            ? std::max<uint64_t>(2ULL << 30, opts_.memory_limit_bytes / 4 * 3) : UINT64_MAX;
        spill_ = row_spill && (opts_.stream_sketch_rows || rows_ > budget / (64 + sizeof(Slot)));
        if (use_blacklist) distribute_blacklist();
        checked_io(grid_.comm(), [&] {
            SketchBuildOptions sb{};
            sb.num_hashes_override = columns;
            sb.min_seq_len = opts_.min_seq_len;
            sb.threads = threads_;
            sb.blacklist = blacklist_.empty() ? nullptr : &blacklist_;
            sketcher_.emplace(profile_, sb);
            lengths_.resize(rows_);
            #pragma omp parallel for schedule(static) num_threads(threads_) if(rows_ >= 65536)
            for (size_t i = 0; i < rows_; ++i)
                lengths_[i] = input_.length(local_id(i));
            if (!streamed_) build_columns(0);
        });
    }

    // In a full pass real == sub. The extra ordinal in the subset wire
    // format can therefore carry a flat snapshot in the same exchange.
    // The receiver restores real in prune(), after sorting whole buckets.
    void partition(uint32_t round, uint32_t part, std::vector<Entry>& out,
                   bool carry = false, const IdT* snapshot = nullptr,
                   LshRoundTiming* timing = nullptr) try {
        auto timer = grid_.metrics().detail(MetricDetail::Index);
        if (!sketcher_ || part >= parts_ || round >= sketcher_->num_hashes() / band_)
            throw CollectiveValidationError("Invalid distributed sketch partition");
        const uint32_t base = spill_ ? round & ~7u : round;
        const size_t lane = round - base;
        std::vector<size_t> prefix;
        checked_io(grid_.comm(), [&] {
            if (indexed_ != base) build_index(base);
            prefix.resize(chunks_ + 1);
            for (size_t c = 0; c < chunks_; ++c) {
                const auto* offsets = index(lane, c);
                prefix[c+1] = prefix[c] + offsets[part+1] - offsets[part];
            }
        });
        out.clear();
        if (push_) push_->clear();
        timer.next(MetricDetail::Exchange);
        std::vector<uint64_t> bounds;
        const uint64_t largest = raw_minima_ && grid_.size() > 1
            ? sample_ranges(lane, part, prefix, bounds)
            : grid_.allreduce_max_u64(prefix.back());
        if (carry && (subset_ || push_ || (rows_ && !snapshot)))
            throw CollectiveValidationError("Invalid sketch label source");
        if (subset_ || carry) exchange<SubsetPacket>(lane, part, prefix, largest, bounds, out, snapshot);
        else exchange<FullPacket>(lane, part, prefix, largest, bounds, out);

        // Neither the grid's relay order nor the radix sort is stable.
        timer.next(MetricDetail::Sort);
        sort_minhash_keys(out, [](const Entry& r) { return r.key; }, threads_, timing);
        if (out.size() < 2) return;
        // Determine disjoint ranges before any thread reorders equal-key records.
        const auto cut = [&](int t) -> size_t {
            const size_t i = out.size() * t / omp_get_num_threads();
            if (!i || i == out.size() || out[i-1].key != out[i].key) return i;
            return std::upper_bound(out.begin()+i, out.end(), out[i].key,
                [](uint64_t k, const Entry& e) { return k < e.key; }) - out.begin();
        };
        #pragma omp parallel num_threads(threads_) if(out.size() >= 65536)
        {
            size_t i = cut(omp_get_thread_num());
            const size_t stop = cut(omp_get_thread_num()+1);
            #pragma omp barrier
            while (i < stop) {
                size_t end = i + 1;
                while (end < stop && out[end].key == out[i].key) ++end;
                if (end > i + 1)
                    std::sort(out.begin()+i, out.begin()+end,
                              [](const Entry& a, const Entry& b) { return a.sub < b.sub; });
                i = end;
            }
        }
    } catch (const std::bad_alloc&) {
        // A rank inside grid routing cannot rejoin the command loop alone.
        std::fprintf(stderr, "[MPI] rank %d cannot allocate sketch routing buffers\n", grid_.rank());
        MPI_Abort(grid_.comm(), 1);
        throw;
    }

private:
    // Key in the high 48 bits and anchor position in the low 16. A full
    // pass has real == sub, so its wire format omits the duplicate ordinal.
    struct Slot { uint64_t packed; IdT sub; };
    struct FullPacket { uint64_t packed; IdT sub; uint32_t length; };
    struct SubsetPacket { uint64_t packed; IdT sub, real; uint32_t length; };
    static constexpr size_t chunk = 1u << 15;
    const MpiGrid& grid_;
    const DistSeqStore& input_;
    BucketPush* const push_;
    const PipelineOptions& opts_;
    const int threads_;
    SimilarityProfile profile_;
    KmerBlacklist blacklist_;
    std::optional<KHFSketcher> sketcher_;
    uint64_t total_ = 0, first_ = 0;
    size_t rows_ = 0, chunks_ = 0;
    uint32_t band_ = 1, parts_ = 1, shift_ = 48;
    uint32_t block_ = UINT32_MAX, indexed_ = UINT32_MAX;
    bool subset_ = false, streamed_ = false, spill_ = false, raw_minima_ = false;
    double seconds_ = 0;
    int fd_ = -1;
    // In a sharded cascade the input owner lends this sorted slice through
    // clear(). Only the coordinator-driven path needs a local receive buffer.
    const IdT* active_ = nullptr;
    std::vector<IdT> scattered_;
    std::vector<uint64_t> active_offsets_;
    std::vector<uint32_t> lengths_, index_;
    std::vector<PackedSketch> columns_;
    std::vector<Slot> ordered_;

    uint64_t local_id(size_t i) const noexcept {
        return subset_ ? active_[i] - input_.global_id_offset() : i;
    }

    void distribute_active(const std::vector<IdT>* active, bool local_active) {
        int subset = active != nullptr;
        MPI_Bcast(&subset, 1, MPI_INT, 0, grid_.comm());
        subset_ = subset;
        if (local_active) {
            checked_io(grid_.comm(), [&] {
                if (subset_ != (active != nullptr) || (active && active->size() > input_.local_num_sequences()))
                    throw std::invalid_argument("Invalid input-owner active slice");
                if (subset_) active_offsets_.resize(grid_.size()+1);
            });
        }
        if (!subset_) {
            if (total_ != input_.global_num_sequences())
                throw CollectiveValidationError("Sketch input size differs from full pass");
            first_ = input_.global_id_offset();
            rows_ = input_.local_num_sequences();
            return;
        }
        if (local_active) {
            // Input ordinal ranges are disjoint and in rank order. The
            // prefix sum is also the exact global sub-ID of local row zero.
            const uint64_t n = active->size();
            MPI_Allgather(&n, 1, MPI_UINT64_T, active_offsets_.data()+1, 1, MPI_UINT64_T, grid_.comm());
            std::partial_sum(active_offsets_.begin(), active_offsets_.end(), active_offsets_.begin());
            if (active_offsets_.back() != total_)
                throw CollectiveValidationError("Active shard sizes differ from pass size");
            first_ = active_offsets_[grid_.rank()];
            rows_ = active->size();
            active_ = active->data();
        } else {
            scatter_active(active);
            active_ = scattered_.data();
        }
        const auto lo = input_.global_id_offset(), hi = lo + input_.local_num_sequences();
        int invalid = 0;
        #pragma omp parallel for schedule(static) num_threads(threads_) reduction(|:invalid) if(rows_ >= 65536)
        for (size_t i = 0; i < rows_; ++i)
            invalid |= active_[i] < lo || active_[i] >= hi || (i && active_[i-1] >= active_[i]);
        if (grid_.allreduce_max_u64(invalid))
            throw CollectiveValidationError("Expected a strictly increasing active ordinal list");
    }

    void scatter_active(const std::vector<IdT>* active) {
        const int ranks = grid_.size(), rank = grid_.rank();
        std::vector<uint64_t> cuts;
        std::vector<int> counts, starts;
        checked_io(grid_.comm(), [&] {
            cuts.resize(ranks+1);
            if (rank) return;
            if (active->size() != total_ || total_ > input_.global_num_sequences())
                throw std::invalid_argument("Invalid active ordinal count");
            const auto& offsets = input_.shard_offsets();
            // Bound each cut by the previous one. Owners validate their
            // portions after the scatter, avoiding a serial O(n) sortedness
            // pass or a call to lower_bound on potentially malformed input.
            for (int r = 1; r < ranks; ++r) {
                uint64_t lo = cuts[r-1], hi = total_;
                while (lo < hi) {
                    const auto mid = lo + (hi-lo)/2;
                    if ((*active)[mid] < offsets[r]) lo = mid+1;
                    else hi = mid;
                }
                cuts[r] = lo;
            }
            cuts[ranks] = total_;
            counts.resize(ranks);
            starts.resize(ranks);
        });
        MPI_Bcast(cuts.data(), ranks+1, MPI_UINT64_T, 0, grid_.comm());
        first_ = cuts[rank];
        rows_ = cuts[rank+1] - first_;
        checked_io(grid_.comm(), [&] { scattered_.resize(rows_); });
        constexpr uint64_t batch = 1u << 26;
        const auto dtype = sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
        for (uint64_t start = 0; start < total_; start += batch) {
            const uint64_t end = std::min(total_, start+batch);
            if (!rank) {
                for (int r = 0; r < ranks; ++r) {
                    const auto a = std::clamp(cuts[r], start, end);
                    starts[r] = static_cast<int>(a-start);
                    counts[r] = static_cast<int>(std::clamp(cuts[r+1], start, end) - a);
                }
            }
            const auto a = std::clamp(first_, start, end);
            const auto n = static_cast<int>(std::clamp(cuts[rank+1], start, end) - a);
            MPI_Scatterv(rank ? nullptr : active->data()+start, counts.data(), starts.data(), dtype,
                         n ? scattered_.data()+(a-first_) : nullptr, n, dtype, 0, grid_.comm());
        }
    }

    void distribute_blacklist() {
        std::vector<uint64_t> codes;
        checked_io(grid_.comm(), [&] {
            if (grid_.rank()) return;
            std::ifstream file(opts_.blacklist_path);
            if (file) codes = KmerBlacklist::read_codes(file, profile_);
        });
        uint64_t count = codes.size();
        MPI_Bcast(&count, 1, MPI_UINT64_T, 0, grid_.comm());
        checked_io(grid_.comm(), [&] { codes.resize(count); });
        constexpr uint64_t batch = 1u << 26;
        for (uint64_t i = 0; i < count; i += batch)
            MPI_Bcast(codes.data()+i, static_cast<int>(std::min(batch, count-i)), MPI_UINT64_T, 0, grid_.comm());
        checked_io(grid_.comm(), [&] { blacklist_.build(codes); });
    }

    // OpenMP workers never issue MPI calls. Local disk/allocation errors
    // rejoin checked_io on the main thread before the next collective.
    template<class Fn>
    void parallel(size_t count, Fn fn) const {
        std::exception_ptr failure;
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads_) if(count > 1)
        for (size_t i = 0; i < count; ++i) {
            try {
                fn(i);
            } catch (...) {
                #pragma omp critical(yclust_sketch_error)
                { if (!failure) failure = std::current_exception(); }
            }
        }
        if (failure) std::rethrow_exception(failure);
    }

    // The ordinary KHF matrix selects patterns by block, while the streamed
    // sketcher selects them by lane. Keep both CPU kernels and schedules.
    void build_columns(uint32_t block) {
        const double start = MPI_Wtime();
        const size_t width = streamed_ ? 8u : sketcher_->num_hashes();
        columns_.resize(rows_ * width);
        constexpr size_t tile = 512;
        parallel((rows_+tile-1)/tile, [&](size_t t) {
            ScratchArena arena(0);
            alignas(64) PackedSketch sk[KHFSketcher::kMaxHashes];
            for (size_t i = t*tile; i < std::min(rows_, (t+1)*tile); ++i) {
                arena.reset();
                const auto seq = input_.decode_local_into_arena(local_id(i), arena);
                if (streamed_) sketcher_->sketch_sequence_block8(seq, block, sk);
                else sketcher_->sketch_sequence(seq, sk);
                for (size_t c = 0; c < width; ++c) columns_[c*rows_+i] = sk[c];
            }
        });
        block_ = block;
        seconds_ += MPI_Wtime() - start;
    }

    void close_spill() noexcept {
        if (fd_ >= 0) ::close(fd_);
        fd_ = -1;
    }

    void open_spill() {
        close_spill();
        const auto dir = opts_.spill_dir.empty() ? std::filesystem::current_path()
                                                 : std::filesystem::path(opts_.spill_dir);
        std::filesystem::create_directories(dir);
        auto file = (dir / "yclust-local-XXXXXX").string();
        fd_ = ::mkstemp(file.data());
        if (fd_ < 0) throw std::system_error(errno, std::generic_category(), "Open sketch spill");
        if (::unlink(file.c_str()) < 0)
            throw std::system_error(errno, std::generic_category(), "Unlink sketch spill");
    }

    template<bool Write>
    void file_slots(Slot* ptr, size_t offset, size_t n) const {
        auto* data = reinterpret_cast<char*>(ptr);
        size_t left = n * sizeof(Slot);
        off_t pos = static_cast<off_t>(offset * sizeof(Slot));
        while (left) {
            const auto bytes = Write ? ::pwrite(fd_, data, left, pos) : ::pread(fd_, data, left, pos);
            if (bytes < 0 && errno == EINTR) continue;
            if (bytes <= 0) throw std::system_error(bytes < 0 ? errno : EIO, std::generic_category(),
                                                   Write ? "Write sketch spill" : "Read sketch spill");
            data += bytes;
            pos += bytes;
            left -= bytes;
        }
    }

    uint32_t* index(size_t lane, size_t c) noexcept {
        return index_.data() + (lane * chunks_ + c) * (parts_+1);
    }

    // Classify each chunk once. Logical partitions can then be requested
    // independently without rescanning the local shard for each partition.
    void build_index(uint32_t base) {
        const double start = MPI_Wtime();
        const auto width = sketcher_->num_hashes();
        const unsigned lanes = spill_ ? std::min(8u, width-base) : 1u;
        std::array<SketchRoundKey, 8> rules;
        for (unsigned l = 0; l < lanes; ++l)
            rules[l] = SketchRoundKey(profile_, total_, width, band_, base+l, streamed_,
                                      opts_.enable_length_pos_keying);
        raw_minima_ = band_ == 1 && !rules[0].use_length;
        index_.assign(lanes * chunks_ * (parts_+1), 0);
        std::vector<PackedSketch> carry;
        const auto col = rules[0].col0;
        if (spill_) {
            if (rows_) open_spill();
        } else {
            if (streamed_ && block_ != col/8) build_columns(col/8);
            // Non-power-of-two band strides can straddle adjacent blocks.
            if (streamed_ && band_ >= 2 && col % 8 == 7) {
                carry.assign(columns_.begin()+7*rows_, columns_.end());
                build_columns(col/8+1);
            }
            ordered_.resize(rows_);
        }
        const size_t c0 = (streamed_ ? col % 8 : col) * rows_;
        const size_t c1 = (streamed_ ? (col+1) % 8 : col+1) * rows_;
        parallel(chunks_, [&](size_t c) {
            const size_t begin = c * chunk, count = std::min(chunk, rows_ - begin);
            std::vector<uint64_t> packed(count * lanes);
            ScratchArena arena(0);
            alignas(64) PackedSketch sk[8];
            for (size_t i = begin; i < begin+count; ++i) {
                if (spill_) {
                    arena.reset();
                    sketcher_->sketch_sequence_block8(input_.decode_local_into_arena(local_id(i), arena),
                                                       base/8, sk);
                } else {
                    sk[0] = carry.empty() ? columns_[c0+i] : carry[i];
                }
                const PackedSketch second = band_ >= 2 ? columns_[c1+i] : PackedSketch{};
                const double log_s = rules[0].use_length ? std::log(double(std::max(1u, lengths_[i]))) : 0;
                for (unsigned l = 0; l < lanes; ++l) {
                    const auto key = rules[l].key_with_log(sk[l], second, lengths_[i], log_s);
                    auto& val = packed[l*count + i-begin];
                    if (key == UINT64_MAX) { val = UINT64_MAX; continue; }
                    val = (key << 16) | sk[l].pos16();
                    ++index(l,c)[(key >> shift_) + 1];
                }
            }
            std::vector<Slot> temp(spill_ ? count : 0);
            std::vector<uint32_t> cursor(parts_);
            for (unsigned l = 0; l < lanes; ++l) {
                auto* offsets = index(l,c);
                for (uint32_t p = 0; p < parts_; ++p) {
                    cursor[p] = offsets[p];
                    offsets[p+1] += offsets[p];
                }
                auto* dst = spill_ ? temp.data() : ordered_.data()+begin;
                for (size_t k = 0; k < count; ++k) {
                    const auto val = packed[l*count+k];
                    if (val == UINT64_MAX) continue;
                    const auto part = (val >> 16) >> shift_;
                    dst[cursor[part]++] = {val, static_cast<IdT>(first_+begin+k)};
                }
                if (spill_) file_slots<true>(dst, l*rows_+begin, offsets[parts_]);
            }
        });
        if (spill_) seconds_ += MPI_Wtime() - start;
        indexed_ = base;
    }

    // Unmixed MinHash minima concentrate near zero. Equal-width ranges
    // would send nearly every record to rank zero. Estimate quantiles within
    // this logical partition, weighting each sample by the exact number of
    // local records it represents, even with highly unequal input shards.
    uint64_t sample_ranges(size_t lane, uint32_t part, const std::vector<size_t>& prefix,
                           std::vector<uint64_t>& bounds) {
        const int peers = grid_.size();
        const uint64_t local = prefix.back();
        std::vector<uint64_t> sizes(peers);
        MPI_Allgather(&local, 1, MPI_UINT64_T, sizes.data(), 1, MPI_UINT64_T, grid_.comm());
        const auto largest = *std::max_element(sizes.begin(), sizes.end());
        uint64_t total = 0;
        for (auto n : sizes) total += n;
        if (total < 2) return largest;

        struct Sample { uint64_t key, weight; };
        const uint64_t budget = std::min<uint64_t>(total, std::min<uint64_t>(128ULL * peers, 1u << 20));
        std::vector<int> counts(peers), starts(peers);
        size_t samples = 0;
        for (int r = 0; r < peers; ++r) {
            const auto n = static_cast<size_t>((__uint128_t(sizes[r]) * budget + total-1) / total);
            starts[r] = static_cast<int>(samples * sizeof(Sample));
            counts[r] = static_cast<int>(n * sizeof(Sample));
            samples += n;
        }
        std::vector<Sample> mine, all;
        checked_io(grid_.comm(), [&] {
            bounds.resize(peers-1);
            if (!grid_.rank()) all.resize(samples);
            const size_t take = counts[grid_.rank()] / sizeof(Sample);
            mine.resize(take);
            // Monotone sample offsets permit short read-ahead on spilled
            // chunks without reading an entire partition a second time.
            std::array<Slot, 256> page;
            size_t page_begin = 0, page_end = 0;
            size_t start = 0;
            for (size_t j = 0; j < take; ++j) {
                const size_t stop = static_cast<size_t>((__uint128_t(j+1) * local) / take);
                const size_t pos = start + (stop-start)/2;
                uint64_t packed;
                if (pos >= page_end) {
                    const size_t c = std::upper_bound(prefix.begin(), prefix.end(), pos)-prefix.begin()-1;
                    const size_t off = c*chunk + index(lane,c)[part] + pos-prefix[c];
                    if (spill_) {
                        page_begin = pos;
                        page_end = std::min(prefix[c+1], pos + page.size());
                        file_slots<false>(page.data(), lane*rows_+off, page_end-page_begin);
                        packed = page[0].packed;
                    } else packed = ordered_[off].packed;
                } else packed = page[pos-page_begin].packed;
                mine[j] = {packed >> 16, stop-start};
                start = stop;
            }
        });
        MPI_Gatherv(mine.data(), counts[grid_.rank()], MPI_BYTE, all.data(),
                    counts.data(), starts.data(), MPI_BYTE, 0, grid_.comm());
        if (!grid_.rank()) {
            std::sort(all.begin(), all.end(),
                      [](const Sample& a, const Sample& b) { return a.key < b.key; });
            size_t i = 0;
            uint64_t before = 0, through = 0, key = 0;
            for (int r = 1; r < peers; ++r) {
                const auto target = static_cast<uint64_t>((__uint128_t(r) * total + peers-1) / peers);
                while (through < target) {
                    before = through;
                    key = all[i].key;
                    do { through += all[i++].weight; } while (i < all.size() && all[i].key == key);
                }
                // Move the cut to the nearer end of an equal-key run. The
                // exclusive upper edge 2^48 fits even for a maximal key.
                bounds[r-1] = key + (through-target <= target-before);
            }
        }
        MPI_Bcast(bounds.data(), peers-1, MPI_UINT64_T, 0, grid_.comm());
        return largest;
    }

    template<class Packet>
    void exchange(size_t lane, uint32_t part, const std::vector<size_t>& prefix,
                  uint64_t largest, const std::vector<uint64_t>& bounds, std::vector<Entry>& out,
                  const IdT* snapshot = nullptr) {
        constexpr size_t wave = 1u << 21;
        // A sender bound alone lets a hot bucket concentrate P whole waves
        // on one receiver. Cap each sender's contribution to each destination
        // so a receive carries at most 512 MiB of payload. On a ragged grid a
        // relay can serve two destination lanes per group. Final bucket
        // storage, unlike these transient buffers, depends on the actual skew.
        const size_t peers = grid_.size();
        // Push uses bytes (excluding the small per-slice headers). A record
        // larger than the peer allowance travels alone and is never split.
        const size_t per_peer = std::max<size_t>(1, (512ULL << 20) / peers / (push_ ? 1 : sizeof(Packet)));
        std::vector<Packet> send, recv;
        const auto real = [](const Packet& x) {
            if constexpr (std::is_same_v<Packet, SubsetPacket>) return x.real;
            else return x.sub;
        };
        const auto cost = [&](int dst, const Packet& x) -> size_t {
            return push_ ? sizeof(Packet) + push_->payload(dst, x.length) : 1;
        };
        const auto mask = (uint64_t{1} << shift_) - 1;
        const auto owner = [&](const Packet& x) noexcept {
            const auto key = x.packed >> 16;
            if (!bounds.empty())
                return static_cast<int>(std::upper_bound(bounds.begin(), bounds.end(), key)-bounds.begin());
            const auto remainder = key & mask;
            return static_cast<int>((static_cast<__uint128_t>(remainder) * grid_.size()) >> shift_);
        };
        for (size_t start = 0; start < largest; start += wave) {
            const size_t end = std::min(prefix.back(), start+wave);
            // Global bound: all ranks take the same collective path, including
            // empty owners. Small jobs need neither histograms nor extra MPI.
            const bool check = push_ || std::min<size_t>(wave, largest-start) > per_peer;
            std::vector<size_t> cuts;
            checked_io(grid_.comm(), [&] {
                send.resize(start < end ? end-start : 0);
                if (send.empty()) return;
                const bool count = push_ || send.size() > per_peer;
                std::vector<size_t> loads(count ? peers * threads_ : 0);
                const size_t first = std::upper_bound(prefix.begin(), prefix.end(), start)-prefix.begin()-1;
                const size_t stop = std::lower_bound(prefix.begin(), prefix.end(), end)-prefix.begin();
                parallel(stop-first, [&](size_t j) {
                    const size_t c = first+j;
                    const size_t a = std::max(start,prefix[c]), b = std::min(end,prefix[c+1]);
                    if (a == b) return;
                    const size_t off = c*chunk + index(lane,c)[part] + (a-prefix[c]);
                    std::vector<Slot> temp;
                    if (spill_) {
                        temp.resize(b-a);
                        file_slots<false>(temp.data(), lane*rows_+off, b-a);
                    }
                    const Slot* src = spill_ ? temp.data() : ordered_.data()+off;
                    auto* hist = count ? loads.data() + peers * omp_get_thread_num() : nullptr;
                    for (size_t k = a; k < b; ++k) {
                        const Slot& row = src[k-a];
                        const auto i = row.sub - first_;
                        auto& x = send[k-start];
                        x.packed = row.packed;
                        x.sub = row.sub;
                        x.length = lengths_[i];
                        if constexpr (std::is_same_v<Packet, SubsetPacket>)
                            x.real = snapshot ? snapshot[i] : active_[i];
                        if (hist) {
                            const int dst = owner(x);
                            hist[dst] += cost(dst, x);
                        }
                    }
                });
                if (!count) return;
                for (size_t base = peers; base < loads.size(); base += peers)
                    for (size_t r = 0; r < peers; ++r) loads[r] += loads[base+r];
                if (*std::max_element(loads.begin(), loads.begin()+peers) <= per_peer) return;

                // Only a skewed sender needs to rescan. Preserve contiguous
                // chunks so no further copy or file I/O is needed.
                std::fill_n(loads.begin(), peers, 0);
                for (size_t i = 0; i < send.size(); ++i) {
                    const int dst = owner(send[i]);
                    const size_t weight = cost(dst, send[i]);
                    if (loads[dst] && loads[dst] + weight > per_peer) {
                        cuts.push_back(i);
                        std::fill_n(loads.begin(), peers, 0);
                    }
                    loads[dst] += weight;
                }
            });
            const size_t steps = check ? grid_.allreduce_max_u64(cuts.size()) + 1 : 1;
            size_t begin = 0;
            for (size_t s = 0; s < steps; ++s) {
                const size_t stop = s < cuts.size() ? cuts[s] : send.size();
                const Packet* ptr = begin < stop ? send.data()+begin : nullptr;
                if (push_) {
                    push_->route(ptr, stop-begin, owner, real, threads_);
                    begin = stop;
                    continue;
                }
                grid_.route_2d_pods(ptr, stop-begin, owner, recv, threads_);
                begin = stop;
                const size_t old = out.size();
                out.resize(old + recv.size());
                #pragma omp parallel for schedule(static) num_threads(threads_) if(recv.size() >= 65536)
                for (size_t i = 0; i < recv.size(); ++i) {
                    const auto& x = recv[i];
                    out[old+i] = {x.packed >> 16, x.sub, real(x), x.length, static_cast<uint16_t>(x.packed)};
                }
            }
        }
        if (push_) push_->unpack<Packet>(real, out, threads_);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
