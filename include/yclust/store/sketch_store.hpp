#pragma once

#include "yclust/core/types.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <vector>

namespace yclust {

// 64-byte aligned binary header for columnar (Structure-of-Arrays) `.sketch` files.
struct alignas(64) SketchFileHeader {
    static constexpr uint64_t kMagic = 0x32565F54534B4359ULL;  // "YCKST_V2"
    static constexpr uint32_t kVersion = 1;

    uint64_t magic = kMagic;
    uint32_t version = kVersion;
    uint32_t num_hashes = 16;
    uint64_t num_sequences = 0;
    uint32_t min_seq_len = 11;
    uint8_t alphabet_size = 20;
    uint8_t seed_span = 9;
    uint8_t seed_weight = 9;
    uint8_t reserved_u8 = 0;
    float target_similarity = 0.90f;
    float target_coverage = 0.80f;
    uint8_t reserved_pad[16] = {};
};

static_assert(sizeof(SketchFileHeader) == 64, "SketchFileHeader must be 64 bytes");

// In-memory Structure-of-Arrays sketch container (`columns[col_idx][seq_id]`).
struct SketchMatrix {
    SketchFileHeader header;
    std::vector<std::vector<PackedSketch>> columns;

    void allocate(uint32_t num_hashes, uint64_t num_sequences) {
        header.num_hashes = num_hashes;
        header.num_sequences = num_sequences;
        columns.resize(num_hashes);
        for (uint32_t c = 0; c < num_hashes; ++c) {
            columns[c].assign(static_cast<size_t>(num_sequences), PackedSketch{});
        }
    }
};

// High-bandwidth columnar sketch file I/O using POSIX pread/pwrite (zero extra copy buffers!).
class SketchStoreIO {
public:
    static void write_matrix(const std::filesystem::path& path, const SketchMatrix& matrix);

    static SketchFileHeader read_header(const std::filesystem::path& path);

    // Parallel multi-threaded `pread` of a single MinHash column directly into `dst[0..N-1]`.
    static void read_column(const std::filesystem::path& path,
                            uint32_t col_idx,
                            PackedSketch* dst,
                            uint64_t num_sequences,
                            size_t io_threads = 4);
};

}  // namespace yclust
