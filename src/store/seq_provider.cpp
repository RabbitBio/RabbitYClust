#include "yclust/store/seq_provider.hpp"

#include <omp.h>

#include <algorithm>
#include <stdexcept>

namespace yclust {

namespace {

aastore::StoreOptions make_store_opts(const SeqProviderOptions& opts) {
    aastore::StoreOptions so{};
    so.preload_bytes = opts.memory_limit_bytes;
    so.threads = std::max<size_t>(1, opts.io_threads);
    so.resident_names = opts.preload_names;
    so.resident_descriptions = false;
    so.index_load_mode = aastore::IndexLoadMode::Mmap;
    return so;
}

}  // namespace

SeqProvider::SeqProvider(const std::filesystem::path& aastore_path,
                         const SeqProviderOptions& opts)
    : store_(aastore_path, make_store_opts(opts)),
      num_seqs_(store_.size()),
      default_io_threads_(std::max<size_t>(1, opts.io_threads)) {
    if (num_seqs_ > static_cast<uint64_t>(kInvalidLocalId)) {
        throw std::runtime_error("Shard sequence count exceeds LocalSeqId 32-bit limit");
    }

    compact_lengths_.resize(static_cast<size_t>(num_seqs_));
    const int nthreads = static_cast<int>(default_io_threads_);

    #pragma omp parallel num_threads(nthreads)
    {
        std::vector<std::pair<LocalSeqId, uint32_t>> local_overflow;
        #pragma omp for schedule(static)
        for (uint64_t i = 0; i < num_seqs_; ++i) {
            const uint64_t len = store_.sequence_length(i);
            if (len < kLengthOverflowSentinel) {
                compact_lengths_[static_cast<size_t>(i)] = static_cast<uint16_t>(len);
            } else {
                compact_lengths_[static_cast<size_t>(i)] = kLengthOverflowSentinel;
                local_overflow.emplace_back(static_cast<LocalSeqId>(i),
                                            static_cast<uint32_t>(len));
            }
        }
        if (!local_overflow.empty()) {
            #pragma omp critical
            {
                for (const auto& kv : local_overflow) {
                    overflow_lengths_.emplace(kv.first, kv.second);
                }
            }
        }
    }
}

uint32_t SeqProvider::lookup_long_length(LocalSeqId id) const noexcept {
    const auto it = overflow_lengths_.find(id);
    return (it != overflow_lengths_.end()) ? it->second : 0u;
}

aastore::Batch SeqProvider::fetch_range(LocalSeqId begin_id,
                                        LocalSeqId end_id,
                                        size_t threads) const {
    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    return store_.sequential_get(begin_id, end_id, ro);
}

void SeqProvider::fetch_into_arena(const LocalSeqId* ids,
                                   size_t count,
                                   ScratchArena& arena,
                                   std::string_view* out_views,
                                   std::vector<aastore::SequenceId>& scratch_id_buf,
                                   bool input_sorted,
                                   size_t threads) const {
    if (count == 0) return;

    scratch_id_buf.resize(count);
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        scratch_id_buf[i] = ids[i];
        total_chars += length(ids[i]);
    }

    char** out_ptrs = arena.allocate<char*>(count);
    char* char_pool = arena.allocate<char>(std::max<size_t>(1, total_chars));

    size_t cursor = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t len_i = length(ids[i]);
        out_ptrs[i] = char_pool + cursor;
        out_views[i] = std::string_view(out_ptrs[i], len_i);
        cursor += len_i;
    }

    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    ro.input_sorted = input_sorted;
    store_.get_into(scratch_id_buf, out_ptrs, count, ro);
}

}  // namespace yclust
