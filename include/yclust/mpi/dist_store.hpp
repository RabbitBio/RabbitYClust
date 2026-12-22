#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace yclust::mpi {

struct DistIngestOptions {
    size_t threads = 1;
    bool keep_descriptions = false;
    bool load_names = true;
    bool verbose = true;
    bool publish_shm = true;
};

struct DistStoreStats {
    uint64_t local_sequences = 0;
    uint64_t global_sequences = 0;
    uint64_t local_residues = 0;
    uint64_t global_residues = 0;
    uint64_t local_packed_bytes = 0;
    double ingest_seconds = 0.0;
};

// Sharded in-RAM 5-bit protein sequence store (`0.625 B/aa` + `10 B/seq` metadata = ~1.1 GB/node at 100B / 20k nodes!).
// Eliminates random Lustre/GPFS pread IOPS completely during LSH and FinalCluster, while supporting:
// 1. Direct parallel byte-range ingestion from uncompressed FASTA (0 temporary files on shared FS!),
// 2. Streaming `.fa.gz` ingestion,
// 3. Parallel slice ingestion from an existing `.aastore` database,
// 4. Sharded `.dist_aastore` hierarchical container build & reload (<= 256 files/subdir, MDS-safe at 20,000 nodes).
class DistSeqStore {
public:
    // On-disk ordinal intervals, independent of the current MPI rank layout.
    struct DiskShard {
        std::filesystem::path path;
        uint64_t begin, end, packed_bytes, overflow_count;
    };

    const std::vector<DiskShard>& disk_shards() const noexcept { return disk_shards_; }

    struct ShmOverflowEntry {
        uint64_t local_id;
        uint32_t full_len;
        uint32_t pad;
    };

    struct ShmPeerView {
        bool valid = false;
        uint64_t local_n = 0;
        uint64_t ov_count = 0;
        const uint64_t* offsets_ptr = nullptr;
        const uint16_t* clens_ptr = nullptr;
        const ShmOverflowEntry* ov_ptr = nullptr;
        const uint8_t* packed_ptr = nullptr;
    };

    DistSeqStore() = default;
    ~DistSeqStore();

    DistSeqStore(const DistSeqStore&) = delete;
    DistSeqStore& operator=(const DistSeqStore&) = delete;

    // Lossless 5-bit amino-acid codec ('A'..'Z' -> 0..25, '*' -> 26; 8 residues -> 5 bytes).
    static constexpr size_t packed_byte_length(uint32_t residue_len) noexcept {
        return (static_cast<size_t>(residue_len) * 5u + 7u) >> 3u;
    }

    static void pack_5bit_sequence(std::string_view ascii_seq, uint8_t* out_packed) noexcept;
    static void unpack_5bit_sequence(const uint8_t* packed_ptr,
                                     uint32_t residue_len,
                                     char* out_ascii) noexcept;

    static std::string_view unpack_into_arena(const uint8_t* packed_ptr,
                                              uint32_t residue_len,
                                              ScratchArena& arena) {
        char* dst = arena.allocate<char>(static_cast<size_t>(residue_len) + 1u);
        unpack_5bit_sequence(packed_ptr, residue_len, dst);
        dst[residue_len] = '\0';
        return std::string_view(dst, residue_len);
    }

    // Ingest local shard `[0 .. local_n)` on `grid` from FASTA, FASTA.gz, `.aastore`, or `.dist_aastore`.
    DistStoreStats open_or_ingest(const MpiGrid& grid,
                                  const std::filesystem::path& input_path,
                                  const DistIngestOptions& opts = {});

    // Collective after ingestion, before constructing readers. Only sequence
    // data is replicated. Ownership and output headers stay on the input cuts.
    void replicate_input(const MpiGrid& grid, size_t threads);

    // Build a sharded `.dist_aastore` directory on disk (`group_XXXX/shard_YYYYYY.bin` + `manifest.txt`).
    static DistStoreStats build_dist_aastore(const MpiGrid& grid,
                                             const std::filesystem::path& fasta_input,
                                             const std::filesystem::path& dist_out_dir,
                                             bool overwrite,
                                             const DistIngestOptions& opts = {});

    ShardId my_shard_id() const noexcept { return shard_id_; }
    uint64_t local_num_sequences() const noexcept { return local_n_; }
    uint64_t global_num_sequences() const noexcept { return global_n_; }
    uint64_t global_id_offset() const noexcept { return global_id_offset_; }
    const std::vector<uint64_t>& shard_offsets() const noexcept { return shard_global_offsets_; }
    uint64_t local_residues() const noexcept { return local_residues_; }
    uint64_t global_residues() const noexcept { return global_residues_; }
    // Aligned contribution of this shard to one packed input replica.
    uint64_t replica_segment_bytes() const noexcept;
    uint64_t local_packed_bytes() const noexcept {
        return local_packed_bytes_;
    }

    GlobalSeqId local_to_global_id(uint64_t local_id) const noexcept {
        return make_global_id(shard_id_, local_id);
    }

    // O(1) P-invariant 0-based global sequence ordinal (`0 .. global_n_ - 1`), matching single-node SeqId!
    uint64_t canonical_ordinal(GlobalSeqId gid) const noexcept {
        return shard_global_offsets_[shard_of(gid)] + local_of(gid);
    }

    uint32_t length(uint64_t local_id) const noexcept {
        const uint16_t v = clens_ptr_[static_cast<size_t>(local_id)];
        return (v != kLengthOverflowSentinel) ? static_cast<uint32_t>(v) : lookup_overflow_length(local_id);
    }

    uint16_t compact_length(uint64_t local_id) const noexcept {
        return clens_ptr_[static_cast<size_t>(local_id)];
    }

    void packed_slice(uint64_t local_id,
                      uint32_t& out_residue_len,
                      const uint8_t*& out_ptr,
                      size_t& out_bytes) const noexcept {
        out_residue_len = length(local_id);
        const uint64_t b0 = offsets_ptr_[static_cast<size_t>(local_id)];
        const uint64_t b1 = offsets_ptr_[static_cast<size_t>(local_id) + 1u];
        out_ptr = packed_ptr_ + b0;
        out_bytes = static_cast<size_t>(b1 - b0);
    }

    bool all_shards_local_or_shm() const noexcept { return all_shards_local_or_shm_; }
    bool has_shared_window() const noexcept { return shm_win_ != MPI_WIN_NULL; }

    // Immutable after ingest. These also point at the published storage
    // when the original vectors have moved into a shared-memory window.
    const uint64_t* local_byte_offsets() const noexcept { return offsets_ptr_; }
    const uint8_t* local_packed_data() const noexcept { return packed_ptr_; }

    // Length-only lookups must not touch either the offsets or packed data.
    bool try_local_or_shm_length(GlobalSeqId gid, uint32_t& length) const noexcept;

    // Zero-copy O(1) lookup for self-owned OR same-node (`MPI_Win_allocate_shared`) sequences!
    bool try_local_or_shm_packed_slice(GlobalSeqId gid,
                                       uint32_t& out_residue_len,
                                       const uint8_t*& out_ptr,
                                       size_t& out_bytes) const noexcept;

    std::string_view decode_local_into_arena(uint64_t local_id, ScratchArena& arena) const {
        uint32_t rlen = 0;
        const uint8_t* ptr = nullptr;
        size_t b = 0;
        packed_slice(local_id, rlen, ptr, b);
        return unpack_into_arena(ptr, rlen, arena);
    }

    // Sample global dataset Renyi collision entropy H2 = -log2(sum_c p_c^2) across all MPI ranks!
    double measure_global_renyi_h2(const MpiGrid& grid,
                                   const SimilarityProfile& prof,
                                   const std::vector<uint64_t>* active_local_ids = nullptr) const;

    // For a .dist_aastore all ranks participate, even those with no records,
    // so a failed deferred read is reported before the output collectives.
    void ensure_local_headers_loaded(size_t threads, bool need_descriptions);

    std::string_view local_name(uint64_t local_id) const noexcept {
        if (name_offsets_.empty()) return {};
        const uint64_t a = name_offsets_[static_cast<size_t>(local_id)];
        const uint64_t b = name_offsets_[static_cast<size_t>(local_id) + 1u];
        return std::string_view(name_chars_.data() + a, static_cast<size_t>(b - a));
    }

    std::string_view local_description(uint64_t local_id) const noexcept {
        if (desc_offsets_.empty()) return {};
        const uint64_t a = desc_offsets_[static_cast<size_t>(local_id)];
        const uint64_t b = desc_offsets_[static_cast<size_t>(local_id) + 1u];
        return std::string_view(desc_chars_.data() + a, static_cast<size_t>(b - a));
    }

    bool has_names() const noexcept { return !name_offsets_.empty(); }
    bool has_descriptions() const noexcept { return !desc_offsets_.empty(); }

    // Pull sequence header names for a sorted unique list of `GlobalSeqId`s across the 2D MPI grid.
    void pull_names_for_gids(const MpiGrid& grid,
                             const GlobalSeqId* sorted_unique_gids,
                             size_t count,
                             std::vector<std::string>& out_names,
                             int omp_threads = 1) const;

    // Zero-heap-per-string flat batch variant (`~3x` lower RAM on 100M..1B unique representatives!).
    void pull_names_batch_for_gids(const MpiGrid& grid,
                                   const GlobalSeqId* sorted_unique_gids,
                                   size_t count,
                                   PulledPackedSeqBatch& out_batch,
                                   int omp_threads = 1) const;

private:
    uint32_t lookup_overflow_length(uint64_t local_id) const noexcept;

    void ingest_from_aastore_slice(const MpiGrid& grid,
                                   const std::filesystem::path& aastore_dir,
                                   const DistIngestOptions& opts);
    void ingest_from_dist_aastore(const MpiGrid& grid,
                                  const std::filesystem::path& dist_dir,
                                  const DistIngestOptions& opts);
    void ingest_from_fasta_parallel(const MpiGrid& grid,
                                    const std::filesystem::path& fasta_path,
                                    uint64_t file_size,
                                    const DistIngestOptions& opts);
    void ingest_from_gzip_fasta(const MpiGrid& grid,
                                const std::filesystem::path& gz_path,
                                const DistIngestOptions& opts);

    void write_shard_binary(const std::filesystem::path& shard_file, bool write_descriptions) const;
    void read_disk_headers(bool need_descriptions);
    void load_headers_from_fasta_slice(size_t threads, bool need_descriptions);

    // Scratch pointers are valid only while filling the store. Once published,
    // all readers use the same immutable views for heap and shared storage.
    struct ShardBuffers {
        uint64_t* offsets = nullptr;
        uint16_t* lengths = nullptr;
        uint8_t* packed = nullptr;
    };
    ShardBuffers allocate_shm_window(const MpiGrid& grid, bool copy_existing);
    void copy_to_shm(const MpiGrid& grid, size_t threads);
    void bind_local_vector_views() noexcept;
    void publish_shm_window(const MpiGrid& grid);
    void free_shm_window() noexcept;

    ShardId shard_id_ = 0;
    uint64_t local_n_ = 0;
    uint64_t global_n_ = 0;
    uint64_t global_id_offset_ = 0;
    uint64_t local_residues_ = 0;
    uint64_t global_residues_ = 0;
    uint64_t local_packed_bytes_ = 0;
    std::vector<uint64_t> shard_global_offsets_;  // P + 1 prefix offsets (`160 KB` at P = 20,000)

    std::vector<uint64_t> seq_byte_offsets_;  // local_n_ + 1 (freed once moved into `shm_win_`)
    std::vector<uint8_t> packed_data_;        // +16 zero padding bytes (freed once moved into `shm_win_`)
    std::vector<uint16_t> compact_lengths_;   // (freed once moved into `shm_win_`)
    std::unordered_map<uint64_t, uint32_t> overflow_lengths_;

    const uint64_t* offsets_ptr_ = nullptr;
    const uint8_t* packed_ptr_ = nullptr;
    const uint16_t* clens_ptr_ = nullptr;
    MPI_Win shm_win_ = MPI_WIN_NULL;
    std::vector<ShmPeerView> shm_peers_;
    bool all_shards_local_or_shm_ = false;

    std::vector<uint64_t> name_offsets_;
    std::vector<char> name_chars_;
    std::vector<uint64_t> desc_offsets_;
    std::vector<char> desc_chars_;

    std::filesystem::path backing_aastore_path_;
    uint64_t backing_slice_begin_ = 0;
    uint64_t backing_slice_end_ = 0;
    struct DiskText {
        uint64_t names, name_bytes, descriptions, description_bytes;
    };
    std::vector<DiskShard> disk_shards_;
    std::vector<DiskText> disk_text_;
    MPI_Comm disk_comm_ = MPI_COMM_NULL;  // Borrowed from the grid for deferred reads.
    std::filesystem::path backing_fasta_path_;
    uint64_t backing_fasta_byte_begin_ = 0;
    uint64_t backing_fasta_byte_end_ = 0;
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
