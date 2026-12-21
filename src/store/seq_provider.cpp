#include "yclust/store/seq_provider.hpp"

#include <fcntl.h>
#include <omp.h>
#include <pthread.h>
#include <signal.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace yclust {

namespace {

aastore::StoreOptions make_store_opts(const SeqProviderOptions& opts) {
    aastore::StoreOptions so{};
    so.preload_bytes = opts.schedule == ReadSchedule::Native ? opts.memory_limit_bytes : 0;
    so.threads = std::max<size_t>(1, opts.io_threads);
    so.resident_names = opts.preload_names;
    so.resident_descriptions = false;
    so.index_load_mode = aastore::IndexLoadMode::Mmap;
    return so;
}

template <typename IdT>
void fetch_into_arena_impl(const SeqProvider& self,
                           const SequenceSource* source,
                           const IdT* ids,
                           size_t count,
                           ScratchArena& arena,
                           std::string_view* out_views,
                           std::vector<aastore::SequenceId>& scratch_id_buf,
                           bool input_sorted,
                           size_t threads) {
    if (count == 0) return;

    scratch_id_buf.resize(count);
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        const uint64_t sid = static_cast<uint64_t>(ids[i]);
        if (sid >= self.num_sequences()) throw std::out_of_range("sequence id out of range");
        scratch_id_buf[i] = sid;
        total_chars += self.length(sid);
    }

    char** out_ptrs = arena.allocate<char*>(count);
    char* char_pool = arena.allocate<char>(std::max<size_t>(1, total_chars));

    size_t cursor = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t len_i = self.length(static_cast<uint64_t>(ids[i]));
        out_ptrs[i] = char_pool + cursor;
        out_views[i] = std::string_view(out_ptrs[i], len_i);
        cursor += len_i;
    }

    if (source) {
        for (size_t i = 0; i < count; ++i) {
            if (!out_views[i].empty()) source->decode(scratch_id_buf[i], out_ptrs[i]);
        }
        return;
    }
    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    ro.input_sorted = input_sorted;
    if (self.disk_schedule() && input_sorted)
        ro.max_merged_range_bytes = ro.max_exact_merged_range_bytes;
    self.raw_store().get_into(scratch_id_buf, out_ptrs, count, ro);
}

}  // namespace

SeqProvider::SeqProvider(const std::filesystem::path& aastore_path,
                         const SeqProviderOptions& opts)
    : store_(std::in_place, aastore_path, make_store_opts(opts)),
      num_seqs_(store_->size()), schedule_(opts.schedule), final_buffer_bytes_(opts.final_buffer_bytes) {
    if (disk_schedule() && !final_buffer_bytes_)
        throw std::invalid_argument("Final clustering requires a positive buffer size");
    initialize_lengths(opts.io_threads);
}

SeqProvider::SeqProvider(const SequenceSource& source, size_t threads, bool lazy_lengths,
                         uint64_t logical_preload_bytes, uint64_t residues)
    : source_(&source), num_seqs_(source.size()) {
    if (lazy_lengths) source_residues_ = residues;
    else initialize_lengths(threads);
    // Some CPU stages (including MegaHub) depend on the logical AAStore
    // preload mode. AAStore packs the concatenated stream, unlike MPI shards
    // whose individual sequences start on byte boundaries.
    const uint64_t bytes = (source_residues_ / 8) * 5 + (source_residues_ % 8 * 5 + 7) / 8;
    if (!logical_preload_bytes) source_storage_mode_ = aastore::StorageMode::NoMemory;
    else if (logical_preload_bytes < bytes) source_storage_mode_ = aastore::StorageMode::PartialMemory;
}

void SeqProvider::initialize_lengths(size_t threads) {
    compact_lengths_.resize(static_cast<size_t>(num_seqs_));
    if (num_seqs_ == 0) return;
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    uint64_t residues = 0, packed_bytes = 0;
    std::exception_ptr error;

    #pragma omp parallel num_threads(nthreads) reduction(+:residues,packed_bytes)
    {
        std::exception_ptr local_error;
        std::vector<std::pair<uint64_t, uint32_t>> local_overflow;
        #pragma omp for schedule(static)
        for (uint64_t i = 0; i < num_seqs_; ++i) {
            if (local_error) continue;
            uint64_t len;
            try {
                len = source_ ? source_->length(i) : store_->sequence_length(i);
            } catch (...) {
                local_error = std::current_exception();
                continue;
            }
            if (source_) {
                residues += len;
                // Each shard record starts on a byte boundary.
                packed_bytes += (len * 5 + 7) / 8;
            }
            if (len < kLengthOverflowSentinel) {
                compact_lengths_[static_cast<size_t>(i)] = static_cast<uint16_t>(len);
            } else {
                compact_lengths_[static_cast<size_t>(i)] = kLengthOverflowSentinel;
                local_overflow.emplace_back(i, static_cast<uint32_t>(len));
            }
        }
        if (local_error || !local_overflow.empty()) {
            #pragma omp critical
            {
                if (local_error && !error) error = local_error;
                for (const auto& kv : local_overflow) {
                    overflow_lengths_.emplace(kv.first, kv.second);
                }
            }
        }
    }
    if (error) std::rethrow_exception(error);
    source_residues_ = residues;
    source_packed_bytes_ = packed_bytes;
}

uint32_t SeqProvider::lookup_long_length(uint64_t id) const noexcept {
    const auto it = overflow_lengths_.find(id);
    return (it != overflow_lengths_.end()) ? it->second : 0u;
}

aastore::Batch SeqProvider::fetch_range(uint64_t begin_id,
                                        uint64_t end_id,
                                        size_t threads) const {
    if (source_) {
        if (begin_id > end_id || end_id > num_seqs_)
            throw std::out_of_range("invalid sequence range");
        aastore::Batch batch;
        const size_t count = static_cast<size_t>(end_id - begin_id);
        batch.offsets.resize(count);
        batch.lengths.resize(count);
        size_t chars = 0;
        for (size_t i = 0; i < count; ++i) {
            batch.offsets[i] = chars;
            batch.lengths[i] = length(begin_id + i);
            chars += batch.lengths[i];
        }
        batch.storage.resize_uninitialized(count ? std::max<size_t>(1, chars) : 0);
        for (size_t i = 0; i < count; ++i) {
            if (batch.lengths[i]) source_->decode(begin_id + i, batch.storage.data() + batch.offsets[i]);
        }
        batch.stats.full_memory = true;
        batch.stats.requested_sequences = count;
        batch.stats.requested_residues = chars;
        batch.stats.workers = count ? 1 : 0;
        return batch;
    }
    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    return store_->sequential_get(begin_id, end_id, ro);
}

void SeqProvider::fetch_into_arena(const uint32_t* ids,
                                   size_t count,
                                   ScratchArena& arena,
                                   std::string_view* out_views,
                                   std::vector<aastore::SequenceId>& scratch_id_buf,
                                   bool input_sorted,
                                   size_t threads) const {
    fetch_into_arena_impl(*this, source_, ids, count, arena, out_views, scratch_id_buf, input_sorted, threads);
}

void SeqProvider::fetch_into_arena(const uint64_t* ids,
                                   size_t count,
                                   ScratchArena& arena,
                                   std::string_view* out_views,
                                   std::vector<aastore::SequenceId>& scratch_id_buf,
                                   bool input_sorted,
                                   size_t threads) const {
    fetch_into_arena_impl(*this, source_, ids, count, arena, out_views, scratch_id_buf, input_sorted, threads);
}

aastore::BuildStats build_aastore_from_fasta(const std::filesystem::path& fasta_or_gz_path,
                                             const std::filesystem::path& store_path,
                                             const aastore::BuildOptions& options) {
    int probe_fd = ::open(fasta_or_gz_path.c_str(), O_RDONLY | O_CLOEXEC);
    if (probe_fd < 0) {
        throw std::runtime_error("cannot open FASTA: " + fasta_or_gz_path.string());
    }
    unsigned char magic[2] = {0, 0};
    ssize_t n_probe = 0;
    do {
        n_probe = ::read(probe_fd, magic, 2);
    } while (n_probe < 0 && errno == EINTR);
    ::close(probe_fd);

    const bool is_gzip = (n_probe == 2 && magic[0] == 0x1fu && magic[1] == 0x8bu);
    if (!is_gzip) {
        return aastore::build_fasta(fasta_or_gz_path, store_path, options);
    }

    int pfd[2] = {-1, -1};
#ifdef __linux__
    if (::pipe2(pfd, O_CLOEXEC) != 0) {
        throw std::runtime_error("pipe2 failed for gzip FASTA stream: " + std::string(std::strerror(errno)));
    }
#ifdef F_SETPIPE_SZ
    (void)::fcntl(pfd[1], F_SETPIPE_SZ, 1 << 20);
#endif
#else
    if (::pipe(pfd) != 0) {
        throw std::runtime_error("pipe failed for gzip FASTA stream: " + std::string(std::strerror(errno)));
    }
#endif

    std::string gz_err;
    const int write_fd = pfd[1];
    std::thread producer([&fasta_or_gz_path, write_fd, &gz_err]() {
        sigset_t sigset;
        sigemptyset(&sigset);
        sigaddset(&sigset, SIGPIPE);
        (void)::pthread_sigmask(SIG_BLOCK, &sigset, nullptr);

        gzFile gz = ::gzopen(fasta_or_gz_path.c_str(), "rb");
        if (!gz) {
            gz_err = "gzopen failed on " + fasta_or_gz_path.string();
            ::close(write_fd);
            return;
        }
        ::gzbuffer(gz, 1u << 20);

        std::vector<char> buf(1u << 20);
        bool broken_pipe = false;
        bool checked_direct = false;
        while (!broken_pipe) {
            const int nr = ::gzread(gz, buf.data(), static_cast<unsigned>(buf.size()));
            if (!checked_direct) {
                checked_direct = true;
                if (::gzdirect(gz) != 0) {
                    gz_err = "corrupt or truncated gzip header";
                    break;
                }
            }
            if (nr < 0) {
                int zerr = Z_OK;
                const char* msg = ::gzerror(gz, &zerr);
                gz_err = (msg && *msg) ? std::string(msg) : "gzread error";
                break;
            }
            if (nr == 0) {
                int zerr = Z_OK;
                const char* msg = ::gzerror(gz, &zerr);
                if (zerr != Z_OK && zerr != Z_STREAM_END) {
                    gz_err = (msg && *msg) ? std::string(msg) : "truncated gzip stream";
                }
                break;
            }
            size_t off = 0;
            const size_t total = static_cast<size_t>(nr);
            while (off < total) {
                const ssize_t nw = ::write(write_fd, buf.data() + off, total - off);
                if (nw < 0) {
                    if (errno == EINTR) continue;
                    broken_pipe = true;
                    break;
                }
                off += static_cast<size_t>(nw);
            }
        }
        const int close_rc = ::gzclose(gz);
        if (close_rc != Z_OK && gz_err.empty() && !broken_pipe) {
            gz_err = "incomplete or corrupted gzip stream (gzclose code " + std::to_string(close_rc) + ")";
        }
        ::close(write_fd);
    });

    const std::filesystem::path pipe_path = "/proc/self/fd/" + std::to_string(pfd[0]);
    aastore::BuildStats stats{};
    std::exception_ptr build_exc;
    try {
        stats = aastore::build_fasta(pipe_path, store_path, options);
    } catch (...) {
        build_exc = std::current_exception();
    }

    if (pfd[0] >= 0) {
        ::close(pfd[0]);
        pfd[0] = -1;
    }
    if (producer.joinable()) {
        producer.join();
    }
    if (!gz_err.empty()) {
        throw std::runtime_error("Failed reading gzip FASTA " + fasta_or_gz_path.string() + ": " + gz_err);
    }
    if (build_exc) {
        std::rethrow_exception(build_exc);
    }
    return stats;
}

}  // namespace yclust
