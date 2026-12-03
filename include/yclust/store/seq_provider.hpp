#pragma once

#include "aastore/store.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/types.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace yclust {

struct SeqProviderOptions {
    uint64_t memory_limit_bytes = 32ULL * 1024 * 1024 * 1024;  // Default 32 GiB preload budget
    size_t io_threads = 8;
    bool preload_names = false;
};

// Build a 5-bit RabbitAAStore database from either an uncompressed FASTA file or a gzip-compressed
// `.fa.gz` / `.fasta.gz` stream (zero temporary uncompressed disk footprint via in-memory POSIX pipe!).
aastore::BuildStats build_aastore_from_fasta(const std::filesystem::path& fasta_or_gz_path,
                                             const std::filesystem::path& store_path,
                                             const aastore::BuildOptions& options);

// High-throughput sequence & metadata provider backed by RabbitAAStore (5-bit packed + SIMD decode).
// Keeps a compact resident `uint16_t lengths_[N]` array (2 bytes/seq = 2 GB per 1B proteins) for
// 1-ns O(1) length/overhang gating without touching sequence bytes on disk or over the network.
class SeqProvider {
public:
    SeqProvider(const std::filesystem::path& aastore_path,
                const SeqProviderOptions& opts = {});

    uint64_t num_sequences() const noexcept { return num_seqs_; }
    uint64_t total_residues() const noexcept { return store_.total_residues(); }
    uint64_t packed_bytes() const noexcept { return store_.packed_bytes(); }
    aastore::StorageMode storage_mode() const noexcept { return store_.storage_mode(); }
    const char* decode_kernel_name() const noexcept { return store_.decode_kernel_name(); }

    // 1-ns O(1) exact sequence length lookup from resident compact table (64-bit clean for 10B..30B+).
    uint32_t length(uint64_t id) const noexcept {
        const uint16_t v = compact_lengths_[static_cast<size_t>(id)];
        return (v != kLengthOverflowSentinel) ? static_cast<uint32_t>(v) : lookup_long_length(id);
    }

    uint16_t compact_length(uint64_t id) const noexcept {
        return compact_lengths_[static_cast<size_t>(id)];
    }

    const uint16_t* compact_lengths_data() const noexcept {
        return compact_lengths_.data();
    }

    // Contiguous range fetch (ideal for lock-free chunked sketching across 0 .. 30B+).
    aastore::Batch fetch_range(uint64_t begin_id,
                               uint64_t end_id,
                               size_t threads = 1) const;

    // Decode an arbitrary batch of 32-bit or 64-bit sequence IDs directly into caller's ScratchArena (ZERO heap alloc!).
    void fetch_into_arena(const uint32_t* ids,
                          size_t count,
                          ScratchArena& arena,
                          std::string_view* out_views,
                          std::vector<aastore::SequenceId>& scratch_id_buf,
                          bool input_sorted = false,
                          size_t threads = 1) const;

    void fetch_into_arena(const uint64_t* ids,
                          size_t count,
                          ScratchArena& arena,
                          std::string_view* out_views,
                          std::vector<aastore::SequenceId>& scratch_id_buf,
                          bool input_sorted = false,
                          size_t threads = 1) const;

    const aastore::Store& raw_store() const noexcept { return store_; }

private:
    uint32_t lookup_long_length(uint64_t id) const noexcept;

    aastore::Store store_;
    uint64_t num_seqs_ = 0;
    size_t default_io_threads_ = 1;
    std::vector<uint16_t> compact_lengths_;
    std::unordered_map<uint64_t, uint32_t> overflow_lengths_;
};

}  // namespace yclust
