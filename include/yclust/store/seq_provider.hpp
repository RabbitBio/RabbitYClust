#pragma once

#include "aastore/store.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/types.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace yclust {

// Storage policy belongs to a file-backed input, never to a temporary window.
enum class ReadSchedule { Native, Disk, Sync, Async, Scan, Ready };

struct SeqProviderOptions {
    uint64_t memory_limit_bytes = 32ULL * 1024 * 1024 * 1024;  // Default 32 GiB preload budget
    size_t io_threads = 1;
    bool preload_names = false;
    ReadSchedule schedule = ReadSchedule::Native;
    uint64_t final_buffer_bytes = 16ULL << 30;
};

// Build a 5-bit RabbitAAStore database from either an uncompressed FASTA file or a gzip-compressed
// `.fa.gz` / `.fasta.gz` stream (zero temporary uncompressed disk footprint via in-memory POSIX pipe!).
aastore::BuildStats build_aastore_from_fasta(const std::filesystem::path& fasta_or_gz_path,
                                             const std::filesystem::path& store_path,
                                             const aastore::BuildOptions& options);

// Immutable, thread-safe view of resident sequences in input order. The source must
// outlive its provider. decode writes exactly length(id) bytes, without a terminator.
class SequenceSource {
public:
    virtual ~SequenceSource() = default;
    virtual uint64_t size() const noexcept = 0;
    virtual uint32_t length(uint64_t id) const = 0;
    virtual void decode(uint64_t id, char* dst) const = 0;
};

// High-throughput sequence & metadata provider backed by RabbitAAStore or a resident source.
// Keeps a compact resident `uint16_t lengths_[N]` array (2 bytes/seq = 2 GB per 1B proteins) for
// 1-ns O(1) length/overhang gating without touching sequence bytes on disk or over the network.
class SeqProvider {
public:
    SeqProvider(const std::filesystem::path& aastore_path,
                const SeqProviderOptions& opts = {});
    // MPI workers may only have a local view of the current work unit.
    // Lazy readers can still reproduce AAStore's preload policy using
    // the pass-independent global residue count from the shard directory.
    SeqProvider(const SequenceSource& source, size_t threads, bool lazy_lengths = false,
                uint64_t logical_preload_bytes = UINT64_MAX, uint64_t residues = 0);

    uint64_t num_sequences() const noexcept { return num_seqs_; }
    uint64_t total_residues() const noexcept { return store_ ? store_->total_residues() : source_residues_; }
    uint64_t packed_bytes() const noexcept { return store_ ? store_->packed_bytes() : source_packed_bytes_; }
    aastore::StorageMode storage_mode() const noexcept {
        return store_ ? store_->storage_mode() : source_storage_mode_;
    }
    const char* decode_kernel_name() const noexcept {
        return store_ ? store_->decode_kernel_name() : "resident source";
    }

    // 1-ns O(1) exact sequence length lookup from resident compact table (64-bit clean for 10B..30B+).
    uint32_t length(uint64_t id) const noexcept {
        if (compact_lengths_.empty()) return source_->length(id);
        const uint16_t v = compact_lengths_[static_cast<size_t>(id)];
        return (v != kLengthOverflowSentinel) ? static_cast<uint32_t>(v) : lookup_long_length(id);
    }

    uint16_t compact_length(uint64_t id) const noexcept {
        if (compact_lengths_.empty()) {
            const uint32_t len = source_->length(id);
            return len < kLengthOverflowSentinel ? static_cast<uint16_t>(len) : kLengthOverflowSentinel;
        }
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

    // Only file-backed providers expose AAStore metadata such as sequence names.
    const aastore::Store& raw_store() const { return store_.value(); }
    ReadSchedule read_schedule() const noexcept { return schedule_; }
    bool disk_schedule() const noexcept { return schedule_ != ReadSchedule::Native; }
    uint64_t final_buffer_bytes() const noexcept { return final_buffer_bytes_; }

private:
    void initialize_lengths(size_t threads);
    uint32_t lookup_long_length(uint64_t id) const noexcept;

    std::optional<aastore::Store> store_;
    const SequenceSource* source_ = nullptr;
    aastore::StorageMode source_storage_mode_ = aastore::StorageMode::FullMemory;
    uint64_t source_residues_ = 0;
    uint64_t source_packed_bytes_ = 0;
    uint64_t num_seqs_ = 0;
    ReadSchedule schedule_ = ReadSchedule::Native;
    uint64_t final_buffer_bytes_ = 0;
    std::vector<uint16_t> compact_lengths_;
    std::unordered_map<uint64_t, uint32_t> overflow_lengths_;
};

}  // namespace yclust
