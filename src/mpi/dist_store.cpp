#include "yclust/mpi/dist_store.hpp"

#ifdef YCLUST_HAS_MPI

#include "aastore/store.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/memory_plan.hpp"

#include <fcntl.h>
#include <omp.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <unordered_set>
#include <utility>

namespace yclust::mpi {

namespace {

constexpr uint64_t kShardBinaryMagic = 0x5943445348443031ULL;  // "YCDSHD01"
constexpr uint64_t kShmWindowMagic   = 0x594353484D534551ULL;  // "YCSHMSEQ"

struct alignas(64) ShmShardHeader {
    uint64_t magic;
    uint64_t local_n;
    uint64_t overflow_count;
    uint64_t packed_alloc_size;
    uint64_t offsets_byte_off;
    uint64_t clens_byte_off;
    uint64_t ov_byte_off;
    uint64_t packed_byte_off;
};

constexpr uint64_t align_up_64(uint64_t x) noexcept {
    return (x + 63ULL) & ~63ULL;
}

// Build compile-time 256-entry ASCII -> 5-bit LUT ('A'..'Z' -> 0..25, '*' -> 26, default 'X' = 23)
constexpr std::array<uint8_t, 256> make_ascii_to_5bit() noexcept {
    std::array<uint8_t, 256> t{};
    for (size_t i = 0; i < 256; ++i) t[i] = 23u;  // 'X' - 'A' = 23
    for (uint8_t c = 0; c < 26; ++c) {
        t[static_cast<size_t>('A' + c)] = c;
        t[static_cast<size_t>('a' + c)] = c;
    }
    t[static_cast<size_t>('*')] = 26u;
    t[static_cast<size_t>('-')] = 27u;
    return t;
}

constexpr std::array<char, 32> make_5bit_to_ascii() noexcept {
    std::array<char, 32> t{};
    for (size_t i = 0; i < 32; ++i) t[i] = 'X';
    for (uint8_t c = 0; c < 26; ++c) t[c] = static_cast<char>('A' + c);
    t[26] = '*';
    t[27] = '-';
    return t;
}

alignas(64) constexpr auto kAsciiTo5Bit = make_ascii_to_5bit();
alignas(64) constexpr auto k5BitToAscii = make_5bit_to_ascii();

bool is_gzip(const std::filesystem::path& p) {
    std::ifstream in(p, std::ios::binary);
    return in.get() == 0x1f && in.get() == 0x8b;
}

// Match AAStore's text writer, including leading whitespace and Ctrl-A.
bool ascii_space(char c) noexcept {
    return c == ' ' || (c >= '\t' && c <= '\r');
}

std::pair<std::string_view, std::string_view> split_header(std::string_view header) {
    while (!header.empty() && ascii_space(header.front())) header.remove_prefix(1);
    size_t end = 0;
    while (end < header.size() && !ascii_space(header[end])) ++end;
    const auto name = header.substr(0, end);
    header.remove_prefix(end);
    while (!header.empty() && ascii_space(header.front())) header.remove_prefix(1);
    return {name, header};
}

void pread_exact(int fd, void* dst, size_t len, uint64_t off) {
    uint8_t* p = static_cast<uint8_t*>(dst);
    size_t rem = len;
    uint64_t cur = off;
    while (rem > 0) {
        const ssize_t r = ::pread(fd, p, std::min<size_t>(rem, 1ULL << 29), static_cast<off_t>(cur));
        if (r < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("pread failed: ") + std::strerror(errno));
        }
        if (r == 0) throw std::runtime_error("Unexpected EOF during pread");
        p += r;
        rem -= static_cast<size_t>(r);
        cur += static_cast<uint64_t>(r);
    }
}

void write_exact_fp(FILE* fp, const void* src, size_t bytes, const std::string& path_str) {
    if (bytes == 0) return;
    if (std::fwrite(src, 1, bytes, fp) != bytes || std::ferror(fp)) {
        throw std::runtime_error("Failed writing shard file: " + path_str);
    }
}

using File = std::unique_ptr<FILE, decltype(&std::fclose)>;
using DiskShard = DistSeqStore::DiskShard;

File open_shard(const DiskShard& shard) {
    File file(std::fopen(shard.path.c_str(), "rb"), std::fclose);
    if (!file) throw std::runtime_error("Cannot open .dist_aastore shard " + shard.path.string());
    return file;
}

constexpr uint64_t kHeaderBytes = 9 * sizeof(uint64_t);
constexpr uint64_t kOverflowBytes = sizeof(uint64_t) + sizeof(uint32_t);

uint64_t overflow_start(const DiskShard& shard) {
    const uint64_t n = shard.end - shard.begin;
    return kHeaderBytes + (n + 1) * sizeof(uint64_t) + n * sizeof(uint16_t);
}

uint64_t packed_start(const DiskShard& shard) {
    return overflow_start(shard) + shard.overflow_count * kOverflowBytes;
}

struct ColumnRange { size_t shard; uint64_t file_offset, dest, bytes; };

template<class Byte>
void read_payload(const std::vector<DiskShard>& shards, const std::vector<ColumnRange>& ranges,
                  std::vector<Byte>& payload, uint64_t bytes, bool padded) {
    payload.resize(bytes + (padded ? 16 : 0));
    if (padded) std::fill_n(payload.data() + bytes, 16, 0);
    for (const auto& range : ranges) {
        const auto file = open_shard(shards[range.shard]);
        pread_exact(fileno(file.get()), payload.data() + range.dest, range.bytes, range.file_offset);
    }
}

// Each V1 column starts with N+1 offsets. Read only the intersecting offsets
// into their final slots. Plan the byte ranges before allocating the payload
// so crossing a shard boundary never reallocates a multi-GiB buffer.
template<class Byte, class Describe>
void read_column(const std::vector<DiskShard>& shards, uint64_t first, uint64_t n,
                 std::vector<uint64_t>& offsets, std::vector<Byte>& payload,
                 Describe describe, std::vector<uint16_t>* lengths = nullptr,
                 std::vector<ColumnRange>* deferred = nullptr) {
    static_assert(sizeof(Byte) == 1);
    std::vector<ColumnRange> ranges;
    offsets.assign(n + 1, 0);
    if (lengths) lengths->resize(n);
    for (size_t i = 0; i < shards.size(); ++i) {
        const auto& shard = shards[i];
        const uint64_t lo = std::max(first, shard.begin);
        const uint64_t hi = std::min(first + n, shard.end);
        if (lo >= hi) continue;
        const uint64_t src = lo - shard.begin, count = hi - lo;
        const uint64_t dst = lo - first, base = offsets[dst];
        const auto [table, bytes] = describe(i);
        auto* out = offsets.data() + dst;
        if (!table) {
            // Missing optional text column in this shard.
            std::fill_n(out + 1, count, base);
            continue;
        }
        const auto file = open_shard(shard);
        const auto index_bytes = (shard.end - shard.begin + 1) * sizeof(uint64_t);
        pread_exact(fileno(file.get()), out, (count + 1) * sizeof(uint64_t),
                    table + src * sizeof(uint64_t));
        if (lengths) {
            pread_exact(fileno(file.get()), lengths->data() + dst, count * sizeof(uint16_t),
                        table + index_bytes + src * sizeof(uint16_t));
        }
        const auto begin = out[0], end = out[count];
        if ((!src && begin) || (hi == shard.end && end != bytes) ||
            begin > end || end > bytes || end - begin > payload.max_size() - base ||
            !std::is_sorted(out, out + count + 1))
            throw std::runtime_error("Invalid .dist_aastore column offsets in " + shard.path.string());
        const uint64_t data = lengths ? packed_start(shard) : table + index_bytes;
        if (end > begin) ranges.push_back({i, data + begin, base, end - begin});
        if (begin != base)
            for (size_t j = 0; j <= count; ++j) out[j] = base + (out[j] - begin);
    }
    if (deferred) *deferred = std::move(ranges);
    else read_payload(shards, ranges, payload, offsets.back(), lengths != nullptr);
}

std::string shard_rel_path(int shard_idx) {
    const int grp = shard_idx / 256;
    char buf[128];
    std::snprintf(buf, sizeof(buf), "group_%04d/shard_%06d.bin", grp, shard_idx);
    return std::string(buf);
}

}  // namespace

void DistSeqStore::pack_5bit_sequence(std::string_view ascii_seq, uint8_t* out_packed) noexcept {
    const size_t n = ascii_seq.size();
    const char* s = ascii_seq.data();
    size_t i = 0;
    size_t o = 0;
    while (i + 8 <= n) {
        const uint64_t w =
            static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 0])]) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 1])]) << 5) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 2])]) << 10) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 3])]) << 15) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 4])]) << 20) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 5])]) << 25) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 6])]) << 30) |
            (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + 7])]) << 35);
        const uint32_t lo32 = static_cast<uint32_t>(w);
        std::memcpy(out_packed + o, &lo32, 4);
        out_packed[o + 4] = static_cast<uint8_t>(w >> 32);
        i += 8;
        o += 5;
    }
    if (i < n) {
        uint64_t w = 0;
        const size_t rem = n - i;
        for (size_t k = 0; k < rem; ++k) {
            w |= (static_cast<uint64_t>(kAsciiTo5Bit[static_cast<unsigned char>(s[i + k])]) << (k * 5u));
        }
        const size_t rem_bytes = (rem * 5u + 7u) >> 3u;
        for (size_t b = 0; b < rem_bytes; ++b) {
            out_packed[o + b] = static_cast<uint8_t>((w >> (b * 8u)) & 0xFFu);
        }
    }
}

void DistSeqStore::unpack_5bit_sequence(const uint8_t* packed_ptr,
                                        uint32_t residue_len,
                                        char* out_ascii) noexcept {
    uint32_t i = 0;
    size_t o = 0;
    while (residue_len - i >= 8u) {
        uint32_t lo32 = 0;
        std::memcpy(&lo32, packed_ptr + o, 4);
        const uint64_t w = static_cast<uint64_t>(lo32) | (static_cast<uint64_t>(packed_ptr[o + 4]) << 32);
        out_ascii[i + 0] = k5BitToAscii[(w >> 0) & 31u];
        out_ascii[i + 1] = k5BitToAscii[(w >> 5) & 31u];
        out_ascii[i + 2] = k5BitToAscii[(w >> 10) & 31u];
        out_ascii[i + 3] = k5BitToAscii[(w >> 15) & 31u];
        out_ascii[i + 4] = k5BitToAscii[(w >> 20) & 31u];
        out_ascii[i + 5] = k5BitToAscii[(w >> 25) & 31u];
        out_ascii[i + 6] = k5BitToAscii[(w >> 30) & 31u];
        out_ascii[i + 7] = k5BitToAscii[(w >> 35) & 31u];
        i += 8u;
        o += 5u;
    }
    if (i < residue_len) {
        const uint32_t rem = residue_len - i;
        const size_t rem_bytes = (static_cast<size_t>(rem) * 5u + 7u) >> 3u;
        uint64_t w = 0;
        for (size_t b = 0; b < rem_bytes; ++b) {
            w |= (static_cast<uint64_t>(packed_ptr[o + b]) << (b * 8u));
        }
        for (uint32_t k = 0; k < rem; ++k) {
            out_ascii[i + k] = k5BitToAscii[(w >> (k * 5u)) & 31u];
        }
    }
}

DistSeqStore::~DistSeqStore() {
    free_shm_window();
}

void DistSeqStore::bind_local_vector_views() noexcept {
    offsets_ptr_ = seq_byte_offsets_.data();
    packed_ptr_ = packed_data_.data();
    clens_ptr_ = compact_lengths_.data();
    local_packed_bytes_ = packed_data_.size() > 16u ? (packed_data_.size() - 16u) : 0ULL;
}

void DistSeqStore::free_shm_window() noexcept {
    shm_peers_.clear();
    all_shards_local_or_shm_ = false;
    if (shm_win_ != MPI_WIN_NULL) {
        int fin = 0;
        MPI_Finalized(&fin);
        if (!fin) {
            MPI_Win_free(&shm_win_);
        }
        shm_win_ = MPI_WIN_NULL;
    }
}

DistSeqStore::ShardBuffers DistSeqStore::allocate_shm_window(const MpiGrid& grid, bool copy_existing) {
    if (grid.size() <= 1) return {};
    const auto comm = grid.shm_comm();
    const uint64_t ov_cnt = overflow_lengths_.size();
    const uint64_t packed_alloc = local_packed_bytes_ + 16;
    const uint64_t off_boff = align_up_64(sizeof(ShmShardHeader));
    const uint64_t clen_boff = align_up_64(off_boff + (local_n_ + 1) * sizeof(uint64_t));
    const uint64_t ov_boff = align_up_64(clen_boff + local_n_ * sizeof(uint16_t));
    const uint64_t pack_boff = align_up_64(ov_boff + ov_cnt * sizeof(ShmOverflowEntry));
    const uint64_t seg_bytes = align_up_64(pack_boff + packed_alloc);

    // Independent --mpi-shm-size groups still share one host's /dev/shm.
    // Singleton groups allocate on the heap and take part only in this vote.
    MPI_Comm host = MPI_COMM_NULL;
    MPI_Comm_split_type(grid.comm(), MPI_COMM_TYPE_SHARED, grid.rank(), MPI_INFO_NULL, &host);
    int host_rank;
    MPI_Comm_rank(host, &host_rank);
    uint64_t node_bytes = grid.shm_size() > 1 ? seg_bytes : 0;
    MPI_Allreduce(MPI_IN_PLACE, &node_bytes, 1, MPI_UINT64_T, MPI_SUM, host);
    int usable = node_bytes <= uint64_t(std::numeric_limits<MPI_Aint>::max());
    if (host_rank == 0) {
        struct statvfs sv{};
        if (::statvfs("/dev/shm", &sv) == 0)
            usable &= node_bytes + (2ULL << 30) <= uint64_t(sv.f_bavail) * sv.f_frsize;
    }
    MPI_Bcast(&usable, 1, MPI_INT, 0, host);
    MPI_Comm_free(&host);
    // The original heap shard remains live until the last memcpy. Every
    // rank joins the check, including those that cannot use a shared window.
    if (copy_existing && !memory_detail::can_stage_shm_copy(
            grid, usable && grid.shm_size() > 1 ? seg_bytes : 0)) return {};
    if (!usable || grid.shm_size() <= 1) return {};

    // Avoid changing the error handler on the grid's borrowed communicator.
    MPI_Comm allocation = MPI_COMM_NULL;
    MPI_Comm_dup(comm, &allocation);
    MPI_Comm_set_errhandler(allocation, MPI_ERRORS_RETURN);
    MPI_Info info = MPI_INFO_NULL;
    MPI_Info_create(&info);
    MPI_Info_set(info, "alloc_shared_noncontig", "true");
    MPI_Win candidate = MPI_WIN_NULL;
    void* ptr = nullptr;
    const int rc = MPI_Win_allocate_shared(static_cast<MPI_Aint>(seg_bytes), 64, info,
                                           allocation, &ptr, &candidate);
    MPI_Info_free(&info);
    MPI_Comm_free(&allocation);
    int allocated = rc == MPI_SUCCESS && candidate != MPI_WIN_NULL;
    MPI_Allreduce(MPI_IN_PLACE, &allocated, 1, MPI_INT, MPI_SUM, comm);
    if (!allocated) return {};
    if (allocated != grid.shm_size()) {
        // A partial window cannot be freed collectively or safely reused.
        if (!grid.shm_rank()) std::fprintf(stderr, "Inconsistent MPI shared sequence window allocation\n");
        MPI_Abort(grid.comm(), 1);
        std::abort();
    }

    int *model = nullptr, found = 0;
    usable = ptr && reinterpret_cast<uintptr_t>(ptr) % alignof(uint64_t) == 0 &&
             MPI_Win_get_attr(candidate, MPI_WIN_MODEL, &model, &found) == MPI_SUCCESS &&
             found && model && *model == MPI_WIN_UNIFIED;
    MPI_Allreduce(MPI_IN_PLACE, &usable, 1, MPI_INT, MPI_MIN, comm);
    if (!usable) {
        MPI_Win_free(&candidate);
        return {};
    }
    shm_win_ = candidate;
    auto* base = static_cast<uint8_t*>(ptr);
    const ShmShardHeader header{kShmWindowMagic, local_n_, ov_cnt, packed_alloc,
                                off_boff, clen_boff, ov_boff, pack_boff};
    std::memcpy(base, &header, sizeof(header));
    auto* ov = reinterpret_cast<ShmOverflowEntry*>(base + ov_boff);
    size_t index = 0;
    for (const auto& item : overflow_lengths_) ov[index++] = {item.first, item.second, 0};
    std::sort(ov, ov + ov_cnt, [](const auto& a, const auto& b) { return a.local_id < b.local_id; });

    ShardBuffers dest{reinterpret_cast<uint64_t*>(base + off_boff),
                      reinterpret_cast<uint16_t*>(base + clen_boff), base + pack_boff};
    offsets_ptr_ = dest.offsets;
    clens_ptr_ = dest.lengths;
    packed_ptr_ = dest.packed;
    return dest;
}

// Formats with unknown packed sizes are already resident when we can
// allocate their window. AAStore fills the same layout directly.
void DistSeqStore::copy_to_shm(const MpiGrid& grid, size_t threads) {
    const auto dest = allocate_shm_window(grid, true);
    if (!dest.packed) return;
    const int nt = static_cast<int>(std::max<size_t>(1, threads));
    #pragma omp parallel for schedule(static) num_threads(nt) if(local_n_ >= 16384 && nt > 1)
    for (size_t i = 0; i < local_n_; ++i) {
        dest.offsets[i] = seq_byte_offsets_[i];
        dest.lengths[i] = compact_lengths_[i];
    }
    dest.offsets[local_n_] = local_packed_bytes_;
    constexpr size_t block = 65536;
    const size_t bytes = packed_data_.size();
    #pragma omp parallel for schedule(static) num_threads(nt) if(bytes >= block * 8 && nt > 1)
    for (size_t i = 0; i < bytes; i += block)
        std::memcpy(dest.packed + i, packed_data_.data() + i, std::min(block, bytes - i));
    std::vector<uint64_t>().swap(seq_byte_offsets_);
    std::vector<uint16_t>().swap(compact_lengths_);
    std::vector<uint8_t>().swap(packed_data_);
}

void DistSeqStore::publish_shm_window(const MpiGrid& grid) {
    if (shm_win_ != MPI_WIN_NULL) {
        MPI_Win_lock_all(MPI_MODE_NOCHECK, shm_win_);
        MPI_Win_sync(shm_win_);
        MPI_Barrier(grid.shm_comm());
        MPI_Win_sync(shm_win_);
        MPI_Win_unlock_all(shm_win_);
    }
    // Every world rank participates, including nodes that fell back to heap.
    checked_io(grid.comm(), [&] {
        if (shm_win_ == MPI_WIN_NULL) return;
        shm_peers_.resize(grid.size());
        for (int sr = 0; sr < grid.shm_size(); ++sr) {
            MPI_Aint size = 0;
            int unit = 0;
            void* ptr = nullptr;
            MPI_Win_shared_query(shm_win_, sr, &size, &unit, &ptr);
            if (!ptr || size < static_cast<MPI_Aint>(sizeof(ShmShardHeader)))
                throw std::runtime_error("Missing shared sequence shard");
            const auto* base = static_cast<const uint8_t*>(ptr);
            ShmShardHeader hdr;
            std::memcpy(&hdr, base, sizeof(hdr));
            if (hdr.magic != kShmWindowMagic || hdr.packed_byte_off > uint64_t(size) ||
                hdr.packed_alloc_size > uint64_t(size) - hdr.packed_byte_off)
                throw std::runtime_error("Invalid shared sequence shard");
            auto& view = shm_peers_[grid.shm_to_world_rank(sr)];
            view.valid = true;
            view.local_n = hdr.local_n;
            view.ov_count = hdr.overflow_count;
            view.offsets_ptr = reinterpret_cast<const uint64_t*>(base + hdr.offsets_byte_off);
            view.clens_ptr = reinterpret_cast<const uint16_t*>(base + hdr.clens_byte_off);
            view.ov_ptr = reinterpret_cast<const ShmOverflowEntry*>(base + hdr.ov_byte_off);
            view.packed_ptr = base + hdr.packed_byte_off;
        }
    });
    all_shards_local_or_shm_ = grid.size() == 1 || (grid.num_nodes() == 1 && shm_win_ != MPI_WIN_NULL);
}

uint64_t DistSeqStore::replica_segment_bytes() const noexcept {
    return align_up_64((local_n_ + 1) * sizeof(uint64_t)) +
           align_up_64(local_n_ * sizeof(uint16_t)) +
           align_up_64(overflow_lengths_.size() * sizeof(ShmOverflowEntry)) +
           align_up_64(local_packed_bytes_ + 16);
}

void DistSeqStore::replicate_input(const MpiGrid& grid, size_t threads) {
    const double start = MPI_Wtime();
    const MPI_Comm comm = grid.comm();
    const bool leader = grid.shm_rank() == 0;
    const char* flag = std::getenv("YCLUST_TEST_FORCE_REPLICA_COPY");
    const bool force = grid.allreduce_max_u64(flag && std::strcmp(flag, "1") == 0) != 0;

    // Each shard keeps its original offset origin and local overflow IDs.
    // There is one small directory per rank, no per-rank global length table.
    struct Segment {
        uint64_t offsets, lengths, overflow, packed, end;
    };
    using Metadata = std::array<uint64_t, 3>;
    const Metadata mine{local_packed_bytes_, overflow_lengths_.size(), uint64_t(grid.shm_node_id())};
    std::vector<Metadata> metadata;
    std::vector<Segment> layout;
    std::vector<ShmPeerView> views;
    checked_io(comm, [&] {
        if (shard_global_offsets_.size() != size_t(grid.size()) + 1 || shard_id_ != ShardId(grid.rank()) ||
            !offsets_ptr_ || (local_n_ && !clens_ptr_) || (local_packed_bytes_ && !packed_ptr_) ||
            offsets_ptr_[0] || offsets_ptr_[local_n_] != local_packed_bytes_)
            throw std::runtime_error("Invalid input shard for MPI replication");
        metadata.resize(grid.size());
        layout.resize(grid.size());
        views.resize(grid.size());
    });
    MPI_Allgather(mine.data(), 3, MPI_UINT64_T, metadata.data(), 3, MPI_UINT64_T, comm);

    uint64_t bytes = 0, packed = 0, receive = 0;
    bool complete = grid.size() == 1 || all_shards_local_or_shm_;
    checked_io(comm, [&] {
        constexpr uint64_t limit = std::min<uint64_t>(std::numeric_limits<MPI_Aint>::max(),
                                                       std::numeric_limits<std::ptrdiff_t>::max());
        const auto reserve = [&](uint64_t count, size_t unit) {
            const auto begin = bytes;
            if (limit - bytes < 63 || count > (limit - bytes - 63) / unit)
                throw std::length_error("MPI input replica exceeds addressable memory");
            bytes = align_up_64(bytes + count * unit);
            return begin;
        };
        for (int r = 0; r < grid.size(); ++r) {
            const auto [payload, overflow, node] = metadata[r];
            const auto n = shard_global_offsets_[r + 1] - shard_global_offsets_[r];
            if (n > kGlobalLocalMask + 1 || overflow > n || node >= uint64_t(grid.num_nodes()) ||
                payload > limit - 16)
                throw std::length_error("Invalid MPI input replica dimensions");
            if (r != grid.rank() && n && (size_t(r) >= shm_peers_.size() ||
                !shm_peers_[r].valid || shm_peers_[r].local_n != n))
                complete = false;
            auto& s = layout[r];
            s.offsets = reserve(n + 1, sizeof(uint64_t));
            s.lengths = reserve(n, sizeof(uint16_t));
            s.overflow = reserve(overflow, sizeof(ShmOverflowEntry));
            s.packed = reserve(payload + 16, 1);
            s.end = bytes;
            packed += payload;
            if (node != mine[2]) receive += s.end - s.offsets;
        }
    });
    const auto report = [&](const char* path, uint64_t received) {
        const auto peak = grid.allreduce_max_u64(received);
        const double elapsed = grid.allreduce_max_f64(MPI_Wtime() - start);
        if (grid.rank() == 0)
            std::fprintf(stderr, "[MPI] Input replica: path=%s nodes=%d bytes/node=%llu packed=%llu "
                         "max_received/node=%llu seconds=%.6f\n", path, grid.num_nodes(),
                         static_cast<unsigned long long>(bytes), static_cast<unsigned long long>(packed),
                         static_cast<unsigned long long>(peak), elapsed);
    };
    if (!force && !grid.allreduce_max_u64(!complete)) {
        all_shards_local_or_shm_ = true;
        report(grid.size() == 1 ? "reuse-local" : "reuse-shm", 0);
        return;
    }

    // --mpi-shm-size can place several independent replicas on the same
    // physical host. Account for all of its shared windows before first touch.
    MPI_Comm host = MPI_COMM_NULL;
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, grid.rank(), MPI_INFO_NULL, &host);
    const uint64_t shared = leader && grid.shm_size() > 1 ? 1 : 0;
    uint64_t copies = 0;
    MPI_Allreduce(&shared, &copies, 1, MPI_UINT64_T, MPI_SUM, host);
    MPI_Comm_free(&host);
    checked_io(comm, [&] {
        if (!shared) return;
        struct statvfs fs{};
        if (::statvfs("/dev/shm", &fs) != 0 || !fs.f_frsize ||
            (bytes + (1ULL << 20) + 4096ULL * grid.shm_size() - 1) / fs.f_frsize >= fs.f_bavail / copies)
            throw std::runtime_error("Insufficient /dev/shm space for MPI input replica (" +
                                     std::to_string(bytes) + " bytes per group, " +
                                     std::to_string(copies) + " shared groups on host)");
    });
    struct Transfer {
        MPI_Comm leaders = MPI_COMM_NULL;
        MPI_Win window = MPI_WIN_NULL;
        bool locked = false;
        ~Transfer() {
            if (locked) MPI_Win_unlock_all(window);
            if (window != MPI_WIN_NULL) MPI_Win_free(&window);
            if (leaders != MPI_COMM_NULL) MPI_Comm_free(&leaders);
        }
    } transfer;
    // The grid numbers nodes in leader order, even with interleaved rank maps.
    MPI_Comm_split(comm, leader ? 0 : MPI_UNDEFINED, grid.shm_node_id(), &transfer.leaders);
    if (leader) MPI_Comm_set_errhandler(transfer.leaders, MPI_ERRORS_RETURN);
    MPI_Comm allocation = MPI_COMM_NULL;
    MPI_Comm_dup(grid.shm_comm(), &allocation);
    MPI_Comm_set_errhandler(allocation, MPI_ERRORS_RETURN);
    void* local = nullptr;
    const int status = MPI_Win_allocate_shared(leader ? static_cast<MPI_Aint>(bytes) : 0, 1,
                                               MPI_INFO_NULL, allocation, &local, &transfer.window);
    MPI_Comm_free(&allocation);
    if (grid.allreduce_max_u64(status != MPI_SUCCESS || transfer.window == MPI_WIN_NULL))
        throw CollectiveValidationError("MPI input replica shared window allocation failed");

    const MPI_Win win = transfer.window;
    MPI_Win_set_errhandler(win, MPI_ERRORS_RETURN);
    void* ptr = nullptr;
    int unit = 0, found = 0;
    int* model = nullptr;
    MPI_Aint capacity = 0;
    const bool valid = MPI_Win_get_attr(win, MPI_WIN_MODEL, &model, &found) == MPI_SUCCESS &&
        found && model && *model == MPI_WIN_UNIFIED &&
        MPI_Win_shared_query(win, 0, &capacity, &unit, &ptr) == MPI_SUCCESS &&
        ptr && capacity == static_cast<MPI_Aint>(bytes) && unit == 1 &&
        reinterpret_cast<uintptr_t>(ptr) % alignof(uint64_t) == 0;
    if (grid.allreduce_max_u64(!valid))
        throw CollectiveValidationError("MPI input replica requires a unified shared memory window");
    transfer.locked = MPI_Win_lock_all(MPI_MODE_NOCHECK, win) == MPI_SUCCESS;
    if (grid.allreduce_max_u64(!transfer.locked))
        throw CollectiveValidationError("Cannot lock MPI input replica window");
    const auto publish = [&] {
        const int before = MPI_Win_sync(win);
        MPI_Barrier(grid.shm_comm());
        const int after = MPI_Win_sync(win);
        if (grid.allreduce_max_u64(before != MPI_SUCCESS || after != MPI_SUCCESS))
            throw CollectiveValidationError("Cannot publish MPI input replica pages");
    };

    auto* base = static_cast<uint8_t*>(ptr);
    const int nt = static_cast<int>(std::clamp<size_t>(threads, 1, std::numeric_limits<int>::max()));
    // Spread first touch over local NUMA domains. Also initialize all alignment
    // gaps and the 16-byte tail padding before transmitting raw byte ranges.
    constexpr uint64_t block = 1ULL << 20;
    const uint64_t blocks = (bytes + block - 1) / block;
    const uint64_t first_block = grid.shm_rank(), stride = grid.shm_size();
    #pragma omp parallel for schedule(static) num_threads(nt) if(blocks > 1 && nt > 1)
    for (uint64_t i = first_block; i < blocks; i += stride)
        std::memset(base + i * block, 0, std::min(block, bytes - i * block));
    publish();

    const auto& s = layout[grid.rank()];
    const auto copy = [&](uint64_t offset, const void* src, uint64_t n) {
        #pragma omp parallel for schedule(static) num_threads(nt) if(n > block && nt > 1)
        for (uint64_t i = 0; i < n; i += block)
            std::memcpy(base + offset + i, static_cast<const uint8_t*>(src) + i, std::min(block, n - i));
    };
    copy(s.offsets, offsets_ptr_, (local_n_ + 1) * sizeof(uint64_t));
    copy(s.lengths, clens_ptr_, local_n_ * sizeof(uint16_t));
    copy(s.packed, packed_ptr_, local_packed_bytes_);
    auto* ov = reinterpret_cast<ShmOverflowEntry*>(base + s.overflow);
    size_t count = 0;
    for (const auto& [lid, len] : overflow_lengths_) ov[count++] = {lid, len, 0};
    std::sort(ov, ov + count, [](const auto& a, const auto& b) { return a.local_id < b.local_id; });
    publish();

    // Exactly one receiver per node. Broadcast directly into its shared image
    // in chunks below the signed MPI count limit, with no per-rank staging.
    bool failed = false;
    if (leader) {
        constexpr uint64_t chunk = 32ULL << 20;
        for (int r = 0; r < grid.size(); ++r) {
            const auto& part = layout[r];
            for (uint64_t i = part.offsets; i < part.end; i += chunk) {
                const auto n = static_cast<int>(std::min(chunk, part.end - i));
                if (MPI_Bcast(base + i, n, MPI_BYTE, int(metadata[r][2]), transfer.leaders) != MPI_SUCCESS)
                    failed = true;
            }
        }
    }
    publish();
    transfer.locked = false;
    if (MPI_Win_unlock_all(win) != MPI_SUCCESS) failed = true;
    if (grid.allreduce_max_u64(failed))
        throw CollectiveValidationError("MPI input replica broadcast failed");
    checked_io(comm, [&] {
        for (int r = 0; r < grid.size(); ++r) {
            const auto& part = layout[r];
            auto& v = views[r];
            v.local_n = shard_global_offsets_[r + 1] - shard_global_offsets_[r];
            v.ov_count = metadata[r][1];
            v.offsets_ptr = reinterpret_cast<const uint64_t*>(base + part.offsets);
            v.clens_ptr = reinterpret_cast<const uint16_t*>(base + part.lengths);
            v.ov_ptr = reinterpret_cast<const ShmOverflowEntry*>(base + part.overflow);
            v.packed_ptr = base + part.packed;
            if (v.offsets_ptr[0] != 0 || v.offsets_ptr[v.local_n] != metadata[r][0])
                throw std::runtime_error("Invalid offsets after MPI input replica transfer");
            v.valid = true;
        }
    });
    free_shm_window();
    shm_win_ = std::exchange(transfer.window, MPI_WIN_NULL);
    shm_peers_.swap(views);
    const auto& own = shm_peers_[shard_id_];
    offsets_ptr_ = own.offsets_ptr;
    clens_ptr_ = own.clens_ptr;
    packed_ptr_ = own.packed_ptr;
    all_shards_local_or_shm_ = true;
    std::vector<uint64_t>().swap(seq_byte_offsets_);
    std::vector<uint16_t>().swap(compact_lengths_);
    std::vector<uint8_t>().swap(packed_data_);
    report(force ? "forced-copy" : "copy", receive);
}

bool DistSeqStore::try_local_or_shm_length(GlobalSeqId gid, uint32_t& out_residue_len) const noexcept {
    const ShardId s = shard_of(gid);
    const uint64_t lid = local_of(gid);
    if (s == shard_id_) {
        out_residue_len = length(lid);
        return true;
    }
    if (static_cast<size_t>(s) >= shm_peers_.size()) return false;
    const ShmPeerView& pv = shm_peers_[static_cast<size_t>(s)];
    if (!pv.valid) return false;
    const uint16_t cl = pv.clens_ptr[static_cast<size_t>(lid)];
    if (cl != kLengthOverflowSentinel) {
        out_residue_len = static_cast<uint32_t>(cl);
    } else {
        const auto* it = std::lower_bound(
            pv.ov_ptr, pv.ov_ptr + pv.ov_count, lid,
            [](const ShmOverflowEntry& e, uint64_t id) noexcept { return e.local_id < id; });
        out_residue_len = (it != pv.ov_ptr + pv.ov_count && it->local_id == lid) ? it->full_len : 0u;
    }
    return true;
}

bool DistSeqStore::try_local_or_shm_packed_slice(GlobalSeqId gid,
                                                 uint32_t& out_residue_len,
                                                 const uint8_t*& out_ptr,
                                                 size_t& out_bytes) const noexcept {
    const ShardId s = shard_of(gid);
    const uint64_t lid = local_of(gid);
    if (s == shard_id_) {
        packed_slice(lid, out_residue_len, out_ptr, out_bytes);
        return true;
    }
    if (!try_local_or_shm_length(gid, out_residue_len)) return false;
    const ShmPeerView& pv = shm_peers_[static_cast<size_t>(s)];
    const uint64_t b0 = pv.offsets_ptr[static_cast<size_t>(lid)];
    const uint64_t b1 = pv.offsets_ptr[static_cast<size_t>(lid) + 1u];
    out_ptr = pv.packed_ptr + b0;
    out_bytes = static_cast<size_t>(b1 - b0);
    return true;
}

uint32_t DistSeqStore::lookup_overflow_length(uint64_t local_id) const noexcept {
    const auto it = overflow_lengths_.find(local_id);
    return (it != overflow_lengths_.end()) ? it->second : 0u;
}

DistStoreStats DistSeqStore::open_or_ingest(const MpiGrid& grid,
                                            const std::filesystem::path& input_path,
                                            const DistIngestOptions& opts) try {
    const auto t0 = std::chrono::steady_clock::now();
    free_shm_window();
    shard_id_ = static_cast<ShardId>(grid.rank());
    backing_aastore_path_.clear();
    backing_slice_begin_ = 0;
    backing_slice_end_ = 0;
    disk_shards_.clear();
    disk_text_.clear();
    disk_comm_ = MPI_COMM_NULL;
    backing_fasta_path_.clear();
    backing_fasta_byte_begin_ = 0;
    backing_fasta_byte_end_ = 0;
    name_offsets_.clear();
    name_chars_.clear();
    desc_offsets_.clear();
    desc_chars_.clear();
    offsets_ptr_ = nullptr;
    packed_ptr_ = nullptr;
    clens_ptr_ = nullptr;
    local_packed_bytes_ = 0;

    // Single Rank-0 metadata check + Bcast eliminates P-way concurrent `stat` storm on Lustre/GPFS!
    int input_kind = 0;  // 0=missing, 1=dist_aastore, 2=aastore, 3=gzip_fasta, 4=fasta
    uint64_t file_size = 0;
    checked_io(grid.comm(), [&] {
        if (grid.rank() != 0) return;
        if (!std::filesystem::exists(input_path)) {
            input_kind = 0;
        } else if (std::filesystem::is_directory(input_path)) {
            input_kind = std::filesystem::exists(input_path / "manifest.txt") ? 1 : 2;
        } else if (is_gzip(input_path)) {
            input_kind = 3;
        } else {
            input_kind = 4;
            file_size = std::filesystem::file_size(input_path);
        }
    });
    MPI_Bcast(&input_kind, 1, MPI_INT, 0, grid.comm());
    if (input_kind == 0) {
        throw CollectiveValidationError("Input path does not exist: " + input_path.string());
    }

    if (input_kind == 1) {
        ingest_from_dist_aastore(grid, input_path, opts);
    } else if (input_kind == 2) {
        ingest_from_aastore_slice(grid, input_path, opts);
    } else if (input_kind == 3) {
        // A compressed stream cannot be revisited by a rank-local header seek.
        auto stream_opts = opts;
        stream_opts.load_names = true;
        ingest_from_gzip_fasta(grid, input_path, stream_opts);
    } else {
        MPI_Bcast(&file_size, 1, MPI_UINT64_T, 0, grid.comm());
        checked_io(grid.comm(), [&] { ingest_from_fasta_parallel(grid, input_path, file_size, opts); });
    }
    if (input_kind != 2) {
        bind_local_vector_views();
        if (opts.publish_shm) copy_to_shm(grid, opts.threads);
    }
    if (opts.publish_shm) publish_shm_window(grid);

    global_n_ = grid.allreduce_sum_u64(local_n_);
    global_id_offset_ = grid.exscan_sum_u64(local_n_);
    global_residues_ = grid.allreduce_sum_u64(local_residues_);

    checked_io(grid.comm(), [&] { shard_global_offsets_.assign(grid.size() + 1, 0); });
    MPI_Allgather(&local_n_, 1, MPI_UINT64_T,
                  shard_global_offsets_.data() + 1, 1, MPI_UINT64_T, grid.comm());
    for (int r = 0; r < grid.size(); ++r)
        shard_global_offsets_[r + 1] += shard_global_offsets_[r];

    DistStoreStats st{};
    st.local_sequences = local_n_;
    st.global_sequences = global_n_;
    st.local_residues = local_residues_;
    st.global_residues = global_residues_;
    st.local_packed_bytes = local_packed_bytes();
    st.ingest_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
} catch (...) {
    // Local I/O failures are propagated before any peer enters publication.
    // Release the collective window even if the caller retains this object.
    free_shm_window();
    offsets_ptr_ = nullptr;
    packed_ptr_ = nullptr;
    clens_ptr_ = nullptr;
    throw;
}

void DistSeqStore::ingest_from_aastore_slice(const MpiGrid& grid,
                                             const std::filesystem::path& aastore_dir,
                                             const DistIngestOptions& opts) {
    std::unique_ptr<aastore::Store> input;
    checked_io(grid.comm(), [&] { input = std::make_unique<aastore::Store>(aastore_dir); });
    const auto& store = *input;
    const uint64_t tot = store.size();
    const uint64_t r = static_cast<uint64_t>(grid.rank());
    const uint64_t p = static_cast<uint64_t>(grid.size());
    const uint64_t s0 = (r * tot) / p;
    const uint64_t s1 = ((r + 1ULL) * tot) / p;

    // Read only the index before deciding where the final shard will live.
    // No rank enters the node-local window collective until all inputs pass.
    checked_io(grid.comm(), [&] {
        backing_aastore_path_ = aastore_dir;
        backing_slice_begin_ = s0;
        backing_slice_end_ = s1;
        local_n_ = s1 - s0;
        if (local_n_ > kGlobalLocalMask + 1)
            throw std::length_error("AAStore slice exceeds local ID capacity");
        overflow_lengths_.clear();
        local_residues_ = 0;
        local_packed_bytes_ = 0;
        for (uint64_t i = 0; i < local_n_; ++i) {
            const auto len = store.sequence_length(s0 + i);
            if (len > UINT32_MAX || len > UINT64_MAX - local_residues_)
                throw std::length_error("AAStore sequence length exceeds MPI store capacity");
            local_residues_ += len;
            local_packed_bytes_ += packed_byte_length(static_cast<uint32_t>(len));
            if (len >= kLengthOverflowSentinel) overflow_lengths_[i] = static_cast<uint32_t>(len);
        }
        // Reopening a heap-backed store must not retain its old image.
        std::vector<uint64_t>().swap(seq_byte_offsets_);
        std::vector<uint16_t>().swap(compact_lengths_);
        std::vector<uint8_t>().swap(packed_data_);
    });

    // The payload is known before the first large allocation for AAStore.
    memory_detail::check_input_allocation(grid, local_packed_bytes_ + 16 +
        (local_n_ + 1) * sizeof(uint64_t) + local_n_ * sizeof(uint16_t));
    auto dest = opts.publish_shm ? allocate_shm_window(grid, false) : ShardBuffers{};
    checked_io(grid.comm(), [&] {
        if (!dest.packed) {
            seq_byte_offsets_.resize(local_n_ + 1);
            compact_lengths_.resize(local_n_);
            packed_data_.resize(local_packed_bytes_ + 16);
            bind_local_vector_views();
            dest = {seq_byte_offsets_.data(), compact_lengths_.data(), packed_data_.data()};
        }
        // Decode one AAStore batch at a time. Its lengths give the next
        // offsets directly, without staging a second copy of either column.
        constexpr uint64_t step = 65536;
        aastore::ReadOptions ro{};
        ro.threads = std::max<size_t>(1, opts.threads);
        ro.input_sorted = true;
        const int nt = static_cast<int>(ro.threads);
        std::vector<std::string_view> views(std::min(step, local_n_));
        uint64_t pos = 0;
        for (uint64_t off = 0; off < local_n_; off += step) {
            const uint64_t end = std::min(local_n_, off + step);
            const auto batch = store.sequential_get(s0 + off, s0 + end, ro);
            if (batch.size() != end - off) throw std::runtime_error("Incomplete AAStore batch");
            for (size_t k = 0; k < batch.size(); ++k) {
                views[k] = batch.view(k);
                const auto len = views[k].size();
                if (len > UINT32_MAX)
                    throw std::length_error("AAStore sequence length exceeds MPI store capacity");
                const auto bytes = packed_byte_length(static_cast<uint32_t>(len));
                if (bytes > local_packed_bytes_ - pos)
                    throw std::runtime_error("AAStore batch exceeds packed shard size");
                dest.offsets[off + k] = pos;
                dest.lengths[off + k] = static_cast<uint16_t>(std::min<size_t>(len, kLengthOverflowSentinel));
                pos += bytes;
            }
            #pragma omp parallel for schedule(static) num_threads(nt)
            for (size_t k = 0; k < batch.size(); ++k)
                pack_5bit_sequence(views[k], dest.packed + dest.offsets[off + k]);
        }
        if (pos != local_packed_bytes_) throw std::runtime_error("AAStore packed shard size mismatch");
        dest.offsets[local_n_] = pos;
        std::fill_n(dest.packed + pos, 16, uint8_t{0});
    });
}

void DistSeqStore::ingest_from_fasta_parallel(const MpiGrid& grid,
                                              const std::filesystem::path& fasta_path,
                                              uint64_t file_size,
                                              const DistIngestOptions& opts) {
    const File file(std::fopen(fasta_path.c_str(), "rb"), std::fclose);
    if (!file) {
        throw std::runtime_error("open failed on FASTA file: " + fasta_path.string());
    }
    const int fd = fileno(file.get());

    const uint64_t r = static_cast<uint64_t>(grid.rank());
    const uint64_t p = static_cast<uint64_t>(grid.size());
    const uint64_t win_beg = (r * file_size) / p;
    const uint64_t win_end = ((r + 1ULL) * file_size) / p;

    // Find exact byte offset of the first FASTA record `>` whose `>` lies in `[win_beg, win_end)`
    // and is either at byte 0 or immediately preceded by `\n`.
    auto find_first_record_from = [&](uint64_t search_start, uint64_t limit_exclusive) -> uint64_t {
        if (search_start >= file_size) return file_size;
        uint64_t cur = (search_start > 0) ? (search_start - 1ULL) : 0ULL;
        char prev = (search_start == 0) ? '\n' : '\0';
        std::vector<char> scan_buf(1ULL << 20);
        while (cur < file_size) {
            const size_t to_read = static_cast<size_t>(std::min<uint64_t>(scan_buf.size(), file_size - cur));
            pread_exact(fd, scan_buf.data(), to_read, cur);
            for (size_t i = 0; i < to_read; ++i) {
                const uint64_t abs_pos = cur + i;
                const char ch = scan_buf[i];
                if (abs_pos >= search_start) {
                    if (abs_pos >= limit_exclusive) return file_size;
                    if (ch == '>' && prev == '\n') {
                        return abs_pos;
                    }
                }
                prev = ch;
            }
            if (cur + to_read > limit_exclusive) return file_size;
            cur += to_read;
        }
        return file_size;
    };

    const uint64_t rec_begin = (win_beg < win_end) ? find_first_record_from(win_beg, win_end) : file_size;
    uint64_t rec_end = file_size;
    if (rec_begin < file_size && win_end < file_size) {
        // Scan forward from `win_end` to find the first `\n>` at `>= win_end` (end of our last owned record)
        uint64_t cur = (win_end > 0) ? (win_end - 1ULL) : 0ULL;
        char prev = (win_end == 0) ? '\n' : '\0';
        std::vector<char> scan_buf(1ULL << 20);
        while (cur < file_size) {
            const size_t to_read = static_cast<size_t>(std::min<uint64_t>(scan_buf.size(), file_size - cur));
            pread_exact(fd, scan_buf.data(), to_read, cur);
            bool found = false;
            for (size_t i = 0; i < to_read; ++i) {
                const uint64_t abs_pos = cur + i;
                const char ch = scan_buf[i];
                if (abs_pos >= win_end && ch == '>' && prev == '\n') {
                    rec_end = abs_pos;
                    found = true;
                    break;
                }
                prev = ch;
            }
            if (found) break;
            cur += to_read;
        }
    }

    backing_fasta_path_ = fasta_path;
    backing_fasta_byte_begin_ = rec_begin;
    backing_fasta_byte_end_ = rec_end;

    seq_byte_offsets_.clear();
    seq_byte_offsets_.push_back(0ULL);
    packed_data_.clear();
    compact_lengths_.clear();
    overflow_lengths_.clear();
    name_offsets_.clear();
    name_chars_.clear();
    desc_offsets_.clear();
    desc_chars_.clear();
    if (opts.load_names) name_offsets_.push_back(0ULL);
    if (opts.keep_descriptions) desc_offsets_.push_back(0ULL);
    local_n_ = 0;
    local_residues_ = 0;

    if (rec_begin >= rec_end || rec_begin >= file_size) {
        packed_data_.resize(16u, 0u);
        return;
    }

    const uint64_t slice_bytes = rec_end - rec_begin;
    // Stream in 256 MiB windows aligned on `\n>` boundaries and parse/5-bit-pack each window in parallel
    // across `opts.threads` OpenMP threads so 300+ GiB FASTA shards saturate NUMA disk & SIMD bandwidth!
    constexpr uint64_t kStreamWin = 256ULL << 20;
    const size_t est_records = static_cast<size_t>(slice_bytes / 320ULL + 1024ULL);
    seq_byte_offsets_.reserve(est_records + 1u);
    compact_lengths_.reserve(est_records);
    packed_data_.reserve(static_cast<size_t>((slice_bytes * 5ULL) / 10ULL + 65536ULL));
    if (opts.load_names) {
        name_offsets_.reserve(est_records + 1u);
        name_chars_.reserve(static_cast<size_t>(slice_bytes / 20ULL + 4096ULL));
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.threads));
    std::string carry;
    std::vector<char> chunk_buf(static_cast<size_t>(std::min<uint64_t>(kStreamWin, slice_bytes)));

    struct ThreadChunk {
        std::vector<uint16_t> clens;
        std::vector<std::pair<uint64_t, uint32_t>> ov_lens;
        std::vector<uint64_t> rel_byte_offs;
        std::vector<uint8_t> packed;
        std::vector<uint64_t> rel_name_offs;
        std::vector<char> name_chars;
        std::vector<uint64_t> rel_desc_offs;
        std::vector<char> desc_chars;
        uint64_t residues = 0;
    };
    std::vector<ThreadChunk> tchunks(static_cast<size_t>(nthreads));

    uint64_t cur = rec_begin;
    while (cur < rec_end) {
        const size_t rd = static_cast<size_t>(std::min<uint64_t>(chunk_buf.size(), rec_end - cur));
        pread_exact(fd, chunk_buf.data(), rd, cur);
        cur += rd;

        carry.append(chunk_buf.data(), rd);
        const bool is_last = (cur >= rec_end);

        // Locate last complete record boundary `\n>` in `carry` (or entire `carry` on `is_last`)
        size_t valid_end = is_last ? carry.size() : 0u;
        if (!is_last && carry.size() >= 2u) {
            for (size_t k = carry.size(); k >= 2u; --k) {
                if (carry[k - 1u] == '>' && carry[k - 2u] == '\n') {
                    valid_end = k - 1u;
                    break;
                }
            }
        }
        if (valid_end == 0u) continue;

        // Partition `[0, valid_end)` into `eff_t` `\n>`-aligned sub-slices
        const int eff_t = (valid_end >= 262144u) ? nthreads : 1;
        std::vector<size_t> cuts(static_cast<size_t>(eff_t + 1), valid_end);
        cuts[0] = 0u;
        for (int t = 1; t < eff_t; ++t) {
            size_t p = (valid_end * static_cast<size_t>(t)) / static_cast<size_t>(eff_t);
            bool found = false;
            while (p + 1u < valid_end) {
                const size_t nl = carry.find('\n', p);
                if (nl == std::string::npos || nl + 1u >= valid_end) break;
                if (carry[nl + 1u] == '>') {
                    cuts[static_cast<size_t>(t)] = nl + 1u;
                    found = true;
                    break;
                }
                p = nl + 1u;
            }
            if (!found) cuts[static_cast<size_t>(t)] = valid_end;
        }
        for (int t = eff_t - 1; t >= 1; --t) {
            if (cuts[static_cast<size_t>(t)] > cuts[static_cast<size_t>(t + 1)]) {
                cuts[static_cast<size_t>(t)] = cuts[static_cast<size_t>(t + 1)];
            }
        }

        #pragma omp parallel for schedule(static) num_threads(eff_t)
        for (int t = 0; t < eff_t; ++t) {
            auto& tc = tchunks[static_cast<size_t>(t)];
            tc.clens.clear();
            tc.ov_lens.clear();
            tc.rel_byte_offs.clear();
            tc.packed.clear();
            tc.rel_name_offs.clear();
            tc.name_chars.clear();
            tc.rel_desc_offs.clear();
            tc.desc_chars.clear();
            tc.residues = 0;

            const size_t sb = cuts[static_cast<size_t>(t)];
            const size_t se = cuts[static_cast<size_t>(t + 1)];
            if (sb >= se) continue;

            std::string seq_clean;
            seq_clean.reserve(4096);
            size_t pos = sb;
            while (pos < se) {
                if (carry[pos] != '>') {
                    const size_t gt = carry.find('>', pos);
                    if (gt == std::string::npos || gt >= se) break;
                    pos = gt;
                }
                size_t next_rec = se;
                size_t sp_search = pos + 1u;
                while (sp_search < se) {
                    const size_t nl_p = carry.find('\n', sp_search);
                    if (nl_p == std::string::npos || nl_p + 1u >= se) break;
                    if (carry[nl_p + 1u] == '>') {
                        next_rec = nl_p + 1u;
                        break;
                    }
                    sp_search = nl_p + 1u;
                }

                const std::string_view rec_text(carry.data() + pos, next_rec - pos);
                pos = next_rec;

                const size_t nl = rec_text.find('\n');
                std::string_view hdr =
                    (nl == std::string_view::npos) ? rec_text.substr(1) : rec_text.substr(1, nl - 1);
                if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);

                const auto [name, desc] = split_header(hdr);

                seq_clean.clear();
                if (nl != std::string_view::npos) {
                    const std::string_view body = rec_text.substr(nl + 1);
                    for (char ch : body) {
                        if (!ascii_space(ch)) seq_clean.push_back(ch);
                    }
                }

                const uint32_t len = static_cast<uint32_t>(seq_clean.size());
                const uint64_t rel_idx = tc.clens.size();
                tc.residues += len;
                if (len >= kLengthOverflowSentinel) {
                    tc.clens.push_back(kLengthOverflowSentinel);
                    tc.ov_lens.emplace_back(rel_idx, len);
                } else {
                    tc.clens.push_back(static_cast<uint16_t>(len));
                }

                const size_t pb = packed_byte_length(len);
                const uint64_t old_off = tc.packed.size();
                tc.packed.resize(static_cast<size_t>(old_off) + pb);
                if (pb > 0) {
                    pack_5bit_sequence(seq_clean, tc.packed.data() + old_off);
                }
                tc.rel_byte_offs.push_back(old_off + pb);

                if (opts.load_names) {
                    tc.name_chars.insert(tc.name_chars.end(), name.begin(), name.end());
                    tc.rel_name_offs.push_back(tc.name_chars.size());
                }
                if (opts.keep_descriptions) {
                    tc.desc_chars.insert(tc.desc_chars.end(), desc.begin(), desc.end());
                    tc.rel_desc_offs.push_back(tc.desc_chars.size());
                }
            }
        }

        // Append packed thread sub-slices in deterministic order `0 .. eff_t - 1`
        for (int t = 0; t < eff_t; ++t) {
            const auto& tc = tchunks[static_cast<size_t>(t)];
            if (tc.clens.empty()) continue;
            const uint64_t base_lid = local_n_;
            const uint64_t base_boff = seq_byte_offsets_.back();
            local_n_ += tc.clens.size();
            local_residues_ += tc.residues;
            compact_lengths_.insert(compact_lengths_.end(), tc.clens.begin(), tc.clens.end());
            for (const auto& [rlid, flen] : tc.ov_lens) {
                overflow_lengths_[base_lid + rlid] = flen;
            }
            for (uint64_t ro : tc.rel_byte_offs) {
                seq_byte_offsets_.push_back(base_boff + ro);
            }
            packed_data_.insert(packed_data_.end(), tc.packed.begin(), tc.packed.end());

            if (opts.load_names) {
                const uint64_t base_noff = name_offsets_.back();
                for (uint64_t ro : tc.rel_name_offs) name_offsets_.push_back(base_noff + ro);
                name_chars_.insert(name_chars_.end(), tc.name_chars.begin(), tc.name_chars.end());
            }
            if (opts.keep_descriptions) {
                const uint64_t base_doff = desc_offsets_.back();
                for (uint64_t ro : tc.rel_desc_offs) desc_offsets_.push_back(base_doff + ro);
                desc_chars_.insert(desc_chars_.end(), tc.desc_chars.begin(), tc.desc_chars.end());
            }
        }

        carry.erase(0, valid_end);
    }

    packed_data_.resize(packed_data_.size() + 16u, 0u);
    if (opts.publish_shm) {
        packed_data_.shrink_to_fit();
        seq_byte_offsets_.shrink_to_fit();
        compact_lengths_.shrink_to_fit();
        name_offsets_.shrink_to_fit();
        name_chars_.shrink_to_fit();
    }
}

void DistSeqStore::ingest_from_gzip_fasta(const MpiGrid& grid,
                                          const std::filesystem::path& gz_path,
                                          const DistIngestOptions& opts) {
    // Stream decompressed FASTA blocks from Rank 0 and distribute records across ranks cleanly.
    seq_byte_offsets_.clear();
    seq_byte_offsets_.push_back(0ULL);
    packed_data_.clear();
    compact_lengths_.clear();
    overflow_lengths_.clear();
    name_offsets_.clear();
    name_chars_.clear();
    desc_offsets_.clear();
    desc_chars_.clear();
    if (opts.load_names) name_offsets_.push_back(0ULL);
    if (opts.keep_descriptions) desc_offsets_.push_back(0ULL);
    local_n_ = 0;
    local_residues_ = 0;

    std::unique_ptr<std::remove_pointer_t<gzFile>, decltype(&gzclose)> gz(nullptr, gzclose);
    uint64_t bytes_per_rank = 1;
    checked_io(grid.comm(), [&] {
        if (grid.rank() != 0) return;
        bytes_per_rank += std::filesystem::file_size(gz_path) / grid.size();
        gz.reset(gzopen(gz_path.c_str(), "rb"));
        if (!gz) {
            throw std::runtime_error("Failed to open gzip FASTA: " + gz_path.string());
        }
        if (gzdirect(gz.get()) != 0) {
            throw std::runtime_error("Invalid or uncompressed .gz stream: " + gz_path.string());
        }
        gzbuffer(gz.get(), 1u << 20);
    });

    std::string carry;
    std::vector<char> rbuf(4ULL << 20);
    std::string seq_clean;
    // Route consecutive chunks to monotonically increasing owners. The
    // compressed offset is used only for balancing, never for record IDs.
    int owner = 0;

    auto append_raw_records = [&](std::string_view text) {
        size_t pos = 0;
        while (pos < text.size()) {
            if (text[pos] != '>') {
                const size_t gt = text.find('>', pos);
                if (gt == std::string_view::npos) break;
                pos = gt;
            }
            size_t next_rec = std::string_view::npos;
            size_t sp = pos + 1;
            while (sp < text.size()) {
                const size_t nl = text.find('\n', sp);
                if (nl == std::string_view::npos || nl + 1 >= text.size()) break;
                if (text[nl + 1] == '>') {
                    next_rec = nl + 1;
                    break;
                }
                sp = nl + 1;
            }
            const size_t end_p = (next_rec == std::string_view::npos) ? text.size() : next_rec;
            const std::string_view rec = text.substr(pos, end_p - pos);
            pos = end_p;

            const size_t nl = rec.find('\n');
            std::string_view hdr = (nl == std::string_view::npos) ? rec.substr(1) : rec.substr(1, nl - 1);
            if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);
            const auto [name, desc] = split_header(hdr);

            seq_clean.clear();
            if (nl != std::string_view::npos) {
                for (char ch : rec.substr(nl + 1)) {
                    if (!ascii_space(ch)) seq_clean.push_back(ch);
                }
            }
            const uint32_t len = static_cast<uint32_t>(seq_clean.size());
            const uint64_t lid = local_n_++;
            local_residues_ += len;
            if (len >= kLengthOverflowSentinel) {
                compact_lengths_.push_back(kLengthOverflowSentinel);
                overflow_lengths_[lid] = len;
            } else {
                compact_lengths_.push_back(static_cast<uint16_t>(len));
            }
            const size_t pb = packed_byte_length(len);
            const uint64_t old_off = seq_byte_offsets_.back();
            packed_data_.resize(static_cast<size_t>(old_off) + pb);
            if (pb > 0) pack_5bit_sequence(seq_clean, packed_data_.data() + old_off);
            seq_byte_offsets_.push_back(old_off + pb);

            if (opts.load_names) {
                name_chars_.insert(name_chars_.end(), name.begin(), name.end());
                name_offsets_.push_back(name_chars_.size());
            }
            if (opts.keep_descriptions) {
                desc_chars_.insert(desc_chars_.end(), desc.begin(), desc.end());
                desc_offsets_.push_back(desc_chars_.size());
            }
        }
    };

    while (true) {
        std::vector<uint64_t> send_counts(static_cast<size_t>(grid.size()), 0ULL);
        std::string payload;
        uint64_t eof_flag = 0;

        checked_io(grid.comm(), [&] {
            if (grid.rank() != 0) return;
            // Always advance, including when one record exceeds the wave size.
            do {
                const int nread = gzread(gz.get(), rbuf.data(), static_cast<unsigned int>(rbuf.size()));
                if (nread < 0) {
                    int gz_err = Z_OK;
                    const std::string msg = gzerror(gz.get(), &gz_err);
                    throw std::runtime_error("Corrupt gzip stream: " + msg);
                }
                if (nread == 0) {
                    eof_flag = 1;
                    break;
                }
                carry.append(rbuf.data(), static_cast<size_t>(nread));
            } while (carry.size() < (8ULL << 20));

            size_t cut = carry.size();
            if (!eof_flag) {
                // Cut at the last `\n>` boundary
                cut = 0;
                for (size_t k = carry.size(); k >= 2; --k) {
                    if (carry[k - 1] == '>' && carry[k - 2] == '\n') {
                        cut = k - 1;
                        break;
                    }
                }
            }
            if (cut > 0) {
                payload.assign(carry.data(), cut);
                send_counts[owner] = payload.size();
                carry.erase(0, cut);
                const auto next = gzoffset(gz.get());
                if (next >= 0)
                    owner = std::max(owner, static_cast<int>(std::min<uint64_t>(
                        grid.size() - 1, static_cast<uint64_t>(next) / bytes_per_rank)));
            }
        });

        std::vector<uint8_t> recv_bytes;
        grid.route_2d_variable_bytes(
            send_counts, reinterpret_cast<const uint8_t*>(payload.data()), recv_bytes);
        checked_io(grid.comm(), [&] {
            if (!recv_bytes.empty())
                append_raw_records(std::string_view(reinterpret_cast<const char*>(recv_bytes.data()), recv_bytes.size()));
        });

        const uint64_t done = grid.allreduce_max_u64((grid.rank() == 0 && eof_flag && carry.empty()) ? 1ULL : 0ULL);
        if (done != 0ULL) break;
    }

    checked_io(grid.comm(), [&] {
        if (gz && gzclose(gz.release()) != Z_OK) {
            throw std::runtime_error("Corrupt or truncated gzip trailer in: " + gz_path.string());
        }
        packed_data_.resize(packed_data_.size() + 16u, 0u);
    });
}

void DistSeqStore::write_shard_binary(const std::filesystem::path& shard_file, bool write_descriptions) const {
    if (!shard_file.parent_path().empty()) {
        std::filesystem::create_directories(shard_file.parent_path());
    }
    const std::string pstr = shard_file.string();
    std::vector<char> iobuf(8ULL << 20);
    File file(std::fopen(pstr.c_str(), "wb"), std::fclose);
    FILE* fp = file.get();
    if (!fp) {
        throw std::runtime_error("Failed to create shard file: " + pstr);
    }
    std::setvbuf(fp, iobuf.data(), _IOFBF, iobuf.size());

    const uint64_t magic = kShardBinaryMagic;
    const uint64_t packed_sz = local_packed_bytes();
    const uint64_t ov_cnt = overflow_lengths_.size();
    const uint64_t has_names_flag = name_offsets_.empty() ? 0ULL : 1ULL;
    const uint64_t has_descs_flag = (write_descriptions && !desc_offsets_.empty()) ? 1ULL : 0ULL;
    const uint64_t name_chars_sz = has_names_flag ? name_chars_.size() : 0ULL;
    const uint64_t desc_chars_sz = has_descs_flag ? desc_chars_.size() : 0ULL;

    write_exact_fp(fp, &magic, sizeof(magic), pstr);
    write_exact_fp(fp, &local_n_, sizeof(local_n_), pstr);
    write_exact_fp(fp, &local_residues_, sizeof(local_residues_), pstr);
    write_exact_fp(fp, &packed_sz, sizeof(packed_sz), pstr);
    write_exact_fp(fp, &ov_cnt, sizeof(ov_cnt), pstr);
    write_exact_fp(fp, &has_names_flag, sizeof(has_names_flag), pstr);
    write_exact_fp(fp, &name_chars_sz, sizeof(name_chars_sz), pstr);
    write_exact_fp(fp, &has_descs_flag, sizeof(has_descs_flag), pstr);
    write_exact_fp(fp, &desc_chars_sz, sizeof(desc_chars_sz), pstr);

    write_exact_fp(fp, offsets_ptr_, (static_cast<size_t>(local_n_) + 1u) * sizeof(uint64_t), pstr);
    write_exact_fp(fp, clens_ptr_, static_cast<size_t>(local_n_) * sizeof(uint16_t), pstr);
    for (const auto& [lid, full_len] : overflow_lengths_) {
        write_exact_fp(fp, &lid, sizeof(uint64_t), pstr);
        write_exact_fp(fp, &full_len, sizeof(uint32_t), pstr);
    }
    write_exact_fp(fp, packed_ptr_, static_cast<size_t>(packed_sz), pstr);

    if (has_names_flag) {
        write_exact_fp(fp, name_offsets_.data(), (static_cast<size_t>(local_n_) + 1u) * sizeof(uint64_t), pstr);
        write_exact_fp(fp, name_chars_.data(), static_cast<size_t>(name_chars_sz), pstr);
    }
    if (has_descs_flag) {
        write_exact_fp(fp, desc_offsets_.data(), (static_cast<size_t>(local_n_) + 1u) * sizeof(uint64_t), pstr);
        write_exact_fp(fp, desc_chars_.data(), static_cast<size_t>(desc_chars_sz), pstr);
    }
    if (std::fclose(file.release()) != 0)
        throw std::runtime_error("Failed closing shard file " + pstr + ": " + std::strerror(errno));
}

void DistSeqStore::ingest_from_dist_aastore(const MpiGrid& grid,
                                            const std::filesystem::path& dist_dir,
                                            const DistIngestOptions& opts) {
    const MPI_Comm comm = grid.comm();
    const size_t rank = grid.rank(), ranks = grid.size();
    // Everyone parses the same manifest. Only rank zero opens the file.
    std::string manifest;
    checked_io(comm, [&] {
        if (rank) return;
        const auto path = dist_dir / "manifest.txt";
        const auto bytes = std::filesystem::file_size(path);
        if (!bytes || bytes > std::numeric_limits<int>::max())
            throw std::runtime_error("Invalid .dist_aastore manifest size in " + dist_dir.string());
        manifest.resize(bytes);
        std::ifstream in(path, std::ios::binary);
        if (!in.read(manifest.data(), bytes))
            throw std::runtime_error("Cannot read " + path.string());
    });
    int bytes = static_cast<int>(manifest.size());
    MPI_Bcast(&bytes, 1, MPI_INT, 0, comm);
    checked_io(comm, [&] { manifest.resize(bytes); });
    MPI_Bcast(manifest.data(), bytes, MPI_CHAR, 0, comm);

    using Header = std::array<uint64_t, 9>;
    static_assert(sizeof(Header) == kHeaderBytes);
    std::vector<Header> headers;
    uint64_t total = 0, residues = 0;
    checked_io(comm, [&] {
        const auto dir = std::filesystem::absolute(dist_dir);
        const auto invalid = [&] {
            throw std::runtime_error("Invalid .dist_aastore manifest in " + dir.string());
        };
        std::istringstream in(manifest);
        std::string tag, magic, rel;
        uint64_t count = 0;
        if (!(in >> tag >> magic) || tag != "magic" || magic != "YCLUST_DIST_AASTORE_V1" ||
            !(in >> tag >> count) || tag != "num_shards" || !count || count > kMaxGlobalShards ||
            !(in >> tag >> total) || tag != "total_sequences" ||
            !(in >> tag >> residues) || tag != "total_residues") invalid();

        std::unordered_set<std::string> paths;
        uint64_t begin = 0;
        for (size_t i = 0; i < count; ++i) {
            uint64_t index, n;
            if (!(in >> tag >> index >> n >> rel) || tag != "shard" || index != i ||
                n > kGlobalLocalMask + 1 || n > total - begin || rel.find('\0') != std::string::npos)
                invalid();
            const std::filesystem::path path(rel);
            if (path.is_absolute() || std::find(path.begin(), path.end(), "..") != path.end())
                invalid();
            const auto normalized = path.lexically_normal();
            if (!normalized.has_filename() || normalized == "." ||
                !paths.insert(normalized.string()).second) invalid();
            disk_shards_.push_back({dir / normalized, begin, begin + n, 0, 0});
            begin += n;
        }
        if (begin != total || (in >> tag)) invalid();

        // Exactly one validator per original shard, also for zero-length shards.
        headers.assign(count, Header{});
        for (size_t i = rank; i < count; i += ranks) {
            auto& s = disk_shards_[i];
            auto& h = headers[i];
            const auto file = open_shard(s);
            const int fd = fileno(file.get());
            pread_exact(fd, h.data(), sizeof(h), 0);
            const auto bad = [&] {
                throw std::runtime_error("Invalid .dist_aastore shard header or size in " + s.path.string());
            };
            struct stat st{};
            if (::fstat(fd, &st) || !S_ISREG(st.st_mode) || st.st_size < 0 ||
                h[0] != kShardBinaryMagic || h[1] != s.end - s.begin || h[4] > h[1] ||
                h[5] > 1 || h[7] > 1 || (!h[5] && h[6]) || (!h[7] && h[8]) ||
                (!h[1] && (h[2] || h[3] || h[6] || h[8]))) bad();
            // Check by subtraction so even a corrupted byte count cannot wrap.
            uint64_t remaining = static_cast<uint64_t>(st.st_size);
            const auto take = [&](uint64_t size) {
                if (size > remaining) bad();
                remaining -= size;
            };
            take(overflow_start(s));
            take(h[4] * kOverflowBytes);
            take(h[3]);
            if (h[5]) take((h[1] + 1) * sizeof(uint64_t));
            take(h[6]);
            if (h[7]) take((h[1] + 1) * sizeof(uint64_t));
            take(h[8]);
            if (remaining) bad();
        }
    });
    MPI_Allreduce(MPI_IN_PLACE, headers.data(), static_cast<int>(9 * headers.size()),
                  MPI_UINT64_T, MPI_MAX, comm);

    const bool direct = disk_shards_.size() == ranks;
    std::vector<uint64_t> boundaries, actual;
    std::vector<ColumnRange> ranges;
    checked_io(comm, [&] {
        uint64_t remaining = residues;
        disk_text_.resize(headers.size());
        actual.resize(headers.size());
        for (size_t i = 0; i < headers.size(); ++i) {
            const auto& h = headers[i];
            if (h[2] > remaining) throw std::runtime_error("Incorrect .dist_aastore residue count");
            remaining -= h[2];
            auto& s = disk_shards_[i];
            s.packed_bytes = h[3];
            s.overflow_count = h[4];
            const auto names = packed_start(s) + h[3];
            const auto desc = names + (h[5] ? (h[1] + 1) * sizeof(uint64_t) + h[6] : 0);
            disk_text_[i] = {h[5] ? names : 0, h[6], h[7] ? desc : 0, h[8]};
        }
        if (remaining) throw std::runtime_error("Incorrect .dist_aastore residue count");

        boundaries.resize(ranks + 1);
        for (size_t r = 0; r < ranks; ++r)
            boundaries[r] = direct ? disk_shards_[r].begin
                                   : total / ranks * r + total % ranks * r / ranks;
        boundaries.back() = total;
        global_id_offset_ = boundaries[rank];
        local_n_ = boundaries[rank + 1] - global_id_offset_;
        if (local_n_ > kGlobalLocalMask + 1)
            throw std::runtime_error("Re-sharded .dist_aastore exceeds local ID capacity");
        read_column(disk_shards_, global_id_offset_, local_n_, seq_byte_offsets_, packed_data_,
                    [&](size_t i) { return std::make_pair(kHeaderBytes, disk_shards_[i].packed_bytes); },
                    &compact_lengths_, &ranges);
        overflow_lengths_.clear();
    });
    // The offsets are already resident. Check only the still-pending payload,
    // including when the requested rank count differs from the disk layout.
    memory_detail::check_input_allocation(grid, seq_byte_offsets_.back() + 16);
    checked_io(comm, [&] {
        read_payload(disk_shards_, ranges, packed_data_, seq_byte_offsets_.back(), true);
    });

    // V1 writes the overflow map in arbitrary order. Scan it once per file
    // and route long lengths by ordinal, in bounded global batches. No rank
    // reads other ranks' packed payload, even when splitting a single file.
    struct LongLength { uint64_t ordinal; uint32_t length; };
    constexpr size_t batch = 1u << 17;
    size_t shard_index = 0;
    while (shard_index < disk_shards_.size() && !disk_shards_[shard_index].overflow_count)
        ++shard_index;
    uint64_t pos = 0;
    while (shard_index < disk_shards_.size()) {
        std::vector<LongLength> outgoing, incoming;
        checked_io(comm, [&] {
            size_t budget = batch;
            while (budget && shard_index < disk_shards_.size()) {
                const auto& s = disk_shards_[shard_index];
                const size_t take = std::min<uint64_t>(budget, s.overflow_count - pos);
                if (take && shard_index % ranks == rank) {
                    const auto file = open_shard(s);
                    std::vector<uint8_t> data(take * kOverflowBytes);
                    pread_exact(fileno(file.get()), data.data(), data.size(),
                                overflow_start(s) + pos * kOverflowBytes);
                    for (size_t j = 0; j < take; ++j) {
                        const auto* record = data.data() + j * kOverflowBytes;
                        uint64_t id;
                        uint32_t len;
                        std::memcpy(&id, record, sizeof(id));
                        std::memcpy(&len, record + sizeof(id), sizeof(len));
                        if (id >= s.end - s.begin || len < kLengthOverflowSentinel)
                            throw std::runtime_error("Invalid overflow entry in " + s.path.string());
                        outgoing.push_back({s.begin + id, len});
                    }
                }
                pos += take;
                budget -= take;
                if (pos == s.overflow_count) {
                    ++shard_index;
                    pos = 0;
                }
            }
        });
        if (direct || ranks == 1) {
            incoming.swap(outgoing);
        } else {
            grid.route_2d_pods(outgoing.data(), outgoing.size(), [&](const LongLength& x) {
                return std::upper_bound(boundaries.begin(), boundaries.end(), x.ordinal)
                     - boundaries.begin() - 1;
            }, incoming);
        }
        checked_io(comm, [&] {
            for (const auto& x : incoming) {
                const uint64_t lid = x.ordinal - global_id_offset_;
                if (lid >= local_n_ || compact_lengths_[lid] != kLengthOverflowSentinel ||
                    !overflow_lengths_.emplace(lid, x.length).second)
                    throw std::runtime_error("Invalid or duplicate .dist_aastore overflow entry");
            }
        });
    }

    checked_io(comm, [&] {
        local_residues_ = 0;
        for (size_t i = 0; i < disk_shards_.size(); ++i) {
            const auto& s = disk_shards_[i];
            const uint64_t lo = std::max(global_id_offset_, s.begin);
            const uint64_t hi = std::min(boundaries[rank + 1], s.end);
            for (uint64_t j = lo; j < hi; ++j) {
                const size_t k = j - global_id_offset_;
                uint32_t len = compact_lengths_[k];
                if (len == kLengthOverflowSentinel) {
                    len = lookup_overflow_length(k);
                    if (!len) throw std::runtime_error("Missing overflow entry in " + s.path.string());
                }
                if (seq_byte_offsets_[k + 1] - seq_byte_offsets_[k] != packed_byte_length(len) ||
                    len > headers[i][2] - actual[i])
                    throw std::runtime_error("Incorrect .dist_aastore length in " + s.path.string());
                actual[i] += len;
            }
            local_residues_ += actual[i];
        }
        if (opts.load_names) read_disk_headers(opts.keep_descriptions);
    });
    MPI_Allreduce(MPI_IN_PLACE, actual.data(), static_cast<int>(actual.size()),
                  MPI_UINT64_T, MPI_SUM, comm);
    for (size_t i = 0; i < headers.size(); ++i)
        if (actual[i] != headers[i][2])
            throw CollectiveValidationError("Incorrect residue count in " + disk_shards_[i].path.string());
    disk_comm_ = comm;
}

void DistSeqStore::read_disk_headers(bool need_descriptions) {
    if (name_offsets_.empty() && std::any_of(disk_text_.begin(), disk_text_.end(),
                                              [](const DiskText& t) { return t.names != 0; })) {
        read_column(disk_shards_, global_id_offset_, local_n_, name_offsets_, name_chars_,
                    [&](size_t i) { return std::make_pair(disk_text_[i].names, disk_text_[i].name_bytes); });
    }
    if (need_descriptions && desc_offsets_.empty() &&
        std::any_of(disk_text_.begin(), disk_text_.end(),
                    [](const DiskText& t) { return t.descriptions != 0; })) {
        read_column(disk_shards_, global_id_offset_, local_n_, desc_offsets_, desc_chars_,
                    [&](size_t i) {
                        return std::make_pair(disk_text_[i].descriptions, disk_text_[i].description_bytes);
                    });
    }
}

DistStoreStats DistSeqStore::build_dist_aastore(const MpiGrid& grid,
                                                const std::filesystem::path& fasta_input,
                                                const std::filesystem::path& dist_out_dir,
                                                bool overwrite,
                                                const DistIngestOptions& opts) {
    const auto t0 = std::chrono::steady_clock::now();
    checked_io(grid.comm(), [&] {
        if (grid.rank() != 0) return;
        if (std::filesystem::exists(dist_out_dir)) {
            if (!overwrite) {
                throw std::runtime_error("Output .dist_aastore already exists (pass --overwrite): " +
                                         dist_out_dir.string());
            }
            // Check for overlap before removing a previous database.
            const auto input = std::filesystem::canonical(fasta_input);
            const auto output = std::filesystem::canonical(dist_out_dir);
            const auto relative = input.lexically_relative(output);
            if (output == output.root_path() || relative.empty() || *relative.begin() != ".." ||
                std::filesystem::equivalent(fasta_input, dist_out_dir))
                throw std::runtime_error("Refusing to overwrite an input path or its parent: " +
                                         dist_out_dir.string());
            std::filesystem::remove_all(dist_out_dir);
        }
        std::filesystem::create_directories(dist_out_dir);
        const int num_grps = (grid.size() + 255) / 256;
        for (int g = 0; g < num_grps; ++g) {
            char gbuf[64];
            std::snprintf(gbuf, sizeof(gbuf), "group_%04d", g);
            std::filesystem::create_directories(dist_out_dir / gbuf);
        }
    });

    DistIngestOptions build_opts = opts;
    build_opts.load_names = true;
    build_opts.publish_shm = false;
    DistSeqStore shard;
    DistStoreStats st = shard.open_or_ingest(grid, fasta_input, build_opts);

    checked_io(grid.comm(), [&] {
        // AAStore input defers names even when load_names was requested.
        if (!shard.backing_aastore_path_.empty())
            shard.ensure_local_headers_loaded(opts.threads, opts.keep_descriptions);
        shard.write_shard_binary(dist_out_dir / shard_rel_path(grid.rank()), opts.keep_descriptions);
    });

    // Publish the manifest only after every shard and the manifest itself
    // have closed successfully. open_or_ingest has already gathered counts.
    checked_io(grid.comm(), [&] {
        if (grid.rank() != 0) return;
        const auto tmp = dist_out_dir / "manifest.txt.tmp";
        std::ofstream ofs(tmp);
        ofs << "magic YCLUST_DIST_AASTORE_V1\n"
            << "num_shards " << grid.size() << "\n"
            << "total_sequences " << st.global_sequences << "\n"
            << "total_residues " << st.global_residues << "\n";
        for (int r = 0; r < grid.size(); ++r) {
            ofs << "shard " << r << " " << (shard.shard_offsets()[r + 1] - shard.shard_offsets()[r])
                << " " << shard_rel_path(r) << "\n";
        }
        ofs.close();
        if (!ofs) throw std::runtime_error("Failed writing manifest " + tmp.string());
        std::filesystem::rename(tmp, dist_out_dir / "manifest.txt");
    });
    st.ingest_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

double DistSeqStore::measure_global_renyi_h2(const MpiGrid& grid,
                                             const SimilarityProfile& prof,
                                             const std::vector<uint64_t>* active_local_ids) const {
    if (prof.alphabet_size <= 1) return 3.68;
    const uint64_t local_cnt = active_local_ids ? active_local_ids->size() : local_n_;
    const uint64_t global_cnt = grid.allreduce_sum_u64(local_cnt);
    if (global_cnt == 0ULL) return 3.68;

    const uint64_t my_beg = grid.exscan_sum_u64(local_cnt);
    const uint64_t my_end = my_beg + local_cnt;
    const size_t sample_cnt = static_cast<size_t>(std::min<uint64_t>(global_cnt, 4096ULL));

    // Exact P-invariant global strided indices `(k * global_cnt) / sample_cnt`, matching single-node bit-for-bit!
    uint64_t local_counts[32] = {};
    ScratchArena arena(1ULL << 20);
    for (size_t k = 0; k < sample_cnt; ++k) {
        const uint64_t g_idx =
            (static_cast<uint64_t>(k) * global_cnt) / static_cast<uint64_t>(sample_cnt);
        if (g_idx < my_beg || g_idx >= my_end) continue;
        arena.reset();
        const uint64_t rel = g_idx - my_beg;
        const uint64_t lid = active_local_ids ? (*active_local_ids)[static_cast<size_t>(rel)] : rel;
        arena.ensure_capacity(static_cast<size_t>(length(lid)) + 256u);
        const std::string_view sv = decode_local_into_arena(lid, arena);
        for (char ch : sv) {
            const uint8_t c = prof.alphabet_lut[static_cast<unsigned char>(ch)];
            if (c < prof.alphabet_size && c < 32) {
                ++local_counts[c];
            }
        }
    }

    uint64_t global_counts[32] = {};
    grid.allreduce_sum_u64_array(local_counts, global_counts, 32);

    uint64_t total_valid = 0;
    for (uint8_t c = 0; c < prof.alphabet_size; ++c) total_valid += global_counts[c];
    if (total_valid == 0) return 3.68;

    double sum_sq = 0.0;
    const double inv = 1.0 / static_cast<double>(total_valid);
    for (uint8_t c = 0; c < prof.alphabet_size; ++c) {
        const double p = static_cast<double>(global_counts[c]) * inv;
        sum_sq += p * p;
    }
    return (sum_sq > 0.0) ? -std::log2(sum_sq) : 3.68;
}

void DistSeqStore::load_headers_from_fasta_slice(size_t threads, bool need_descriptions) {
    name_offsets_.clear();
    name_chars_.clear();
    desc_offsets_.clear();
    desc_chars_.clear();
    name_offsets_.push_back(0ULL);
    if (need_descriptions) desc_offsets_.push_back(0ULL);

    if (local_n_ == 0 || backing_fasta_byte_begin_ >= backing_fasta_byte_end_) return;

    const int fd = ::open(backing_fasta_path_.c_str(), O_RDONLY);
    if (fd < 0) {
        throw std::runtime_error("open failed reloading FASTA headers: " + backing_fasta_path_.string());
    }

    const uint64_t slice_bytes = backing_fasta_byte_end_ - backing_fasta_byte_begin_;
    constexpr uint64_t kStreamWin = 256ULL << 20;
    name_offsets_.reserve(static_cast<size_t>(local_n_) + 1u);
    name_chars_.reserve(static_cast<size_t>(local_n_) * 18u + 4096u);
    if (need_descriptions) {
        desc_offsets_.reserve(static_cast<size_t>(local_n_) + 1u);
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    std::string carry;
    std::vector<char> chunk_buf(static_cast<size_t>(std::min<uint64_t>(kStreamWin, slice_bytes)));

    struct HdrThreadChunk {
        std::vector<uint64_t> rel_name_offs;
        std::vector<char> name_chars;
        std::vector<uint64_t> rel_desc_offs;
        std::vector<char> desc_chars;
    };
    std::vector<HdrThreadChunk> tchunks(static_cast<size_t>(nthreads));

    uint64_t cur = backing_fasta_byte_begin_;
    while (cur < backing_fasta_byte_end_) {
        const size_t rd = static_cast<size_t>(std::min<uint64_t>(chunk_buf.size(), backing_fasta_byte_end_ - cur));
        pread_exact(fd, chunk_buf.data(), rd, cur);
        cur += rd;

        carry.append(chunk_buf.data(), rd);
        const bool is_last = (cur >= backing_fasta_byte_end_);

        size_t valid_end = is_last ? carry.size() : 0u;
        if (!is_last && carry.size() >= 2u) {
            for (size_t k = carry.size(); k >= 2u; --k) {
                if (carry[k - 1u] == '>' && carry[k - 2u] == '\n') {
                    valid_end = k - 1u;
                    break;
                }
            }
        }
        if (valid_end == 0u) continue;

        const int eff_t = (valid_end >= 262144u) ? nthreads : 1;
        std::vector<size_t> cuts(static_cast<size_t>(eff_t + 1), valid_end);
        cuts[0] = 0u;
        for (int t = 1; t < eff_t; ++t) {
            size_t p = (valid_end * static_cast<size_t>(t)) / static_cast<size_t>(eff_t);
            bool found = false;
            while (p + 1u < valid_end) {
                const size_t nl = carry.find('\n', p);
                if (nl == std::string::npos || nl + 1u >= valid_end) break;
                if (carry[nl + 1u] == '>') {
                    cuts[static_cast<size_t>(t)] = nl + 1u;
                    found = true;
                    break;
                }
                p = nl + 1u;
            }
            if (!found) cuts[static_cast<size_t>(t)] = valid_end;
        }
        for (int t = eff_t - 1; t >= 1; --t) {
            if (cuts[static_cast<size_t>(t)] > cuts[static_cast<size_t>(t + 1)]) {
                cuts[static_cast<size_t>(t)] = cuts[static_cast<size_t>(t + 1)];
            }
        }

        #pragma omp parallel for schedule(static) num_threads(eff_t)
        for (int t = 0; t < eff_t; ++t) {
            auto& tc = tchunks[static_cast<size_t>(t)];
            tc.rel_name_offs.clear();
            tc.name_chars.clear();
            tc.rel_desc_offs.clear();
            tc.desc_chars.clear();

            const size_t sb = cuts[static_cast<size_t>(t)];
            const size_t se = cuts[static_cast<size_t>(t + 1)];
            if (sb >= se) continue;

            size_t pos = sb;
            while (pos < se) {
                if (carry[pos] != '>') {
                    const size_t gt = carry.find('>', pos);
                    if (gt == std::string::npos || gt >= se) break;
                    pos = gt;
                }
                size_t next_rec = se;
                const size_t nl = carry.find('\n', pos);
                std::string_view hdr =
                    (nl == std::string::npos || nl >= se)
                        ? std::string_view(carry.data() + pos + 1u, se - (pos + 1u))
                        : std::string_view(carry.data() + pos + 1u, nl - (pos + 1u));
                if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);

                if (nl != std::string::npos && nl + 1u < se) {
                    size_t sp_search = nl;
                    while (sp_search < se) {
                        const size_t nl_p = carry.find('\n', sp_search);
                        if (nl_p == std::string::npos || nl_p + 1u >= se) break;
                        if (carry[nl_p + 1u] == '>') {
                            next_rec = nl_p + 1u;
                            break;
                        }
                        sp_search = nl_p + 1u;
                    }
                }
                pos = next_rec;

                const auto [name, desc] = split_header(hdr);
                tc.name_chars.insert(tc.name_chars.end(), name.begin(), name.end());
                tc.rel_name_offs.push_back(tc.name_chars.size());

                if (need_descriptions) {
                    tc.desc_chars.insert(tc.desc_chars.end(), desc.begin(), desc.end());
                    tc.rel_desc_offs.push_back(tc.desc_chars.size());
                }
            }
        }

        for (int t = 0; t < eff_t; ++t) {
            const auto& tc = tchunks[static_cast<size_t>(t)];
            if (tc.rel_name_offs.empty()) continue;
            const uint64_t base_noff = name_offsets_.back();
            for (uint64_t ro : tc.rel_name_offs) name_offsets_.push_back(base_noff + ro);
            name_chars_.insert(name_chars_.end(), tc.name_chars.begin(), tc.name_chars.end());
            if (need_descriptions) {
                const uint64_t base_doff = desc_offsets_.back();
                for (uint64_t ro : tc.rel_desc_offs) desc_offsets_.push_back(base_doff + ro);
                desc_chars_.insert(desc_chars_.end(), tc.desc_chars.begin(), tc.desc_chars.end());
            }
        }
        carry.erase(0, valid_end);
    }
    ::close(fd);
    if (name_offsets_.size() != static_cast<size_t>(local_n_) + 1u) {
        throw std::runtime_error(
            "Reloaded FASTA header count mismatch in " + backing_fasta_path_.string());
    }
}

void DistSeqStore::ensure_local_headers_loaded(size_t threads, bool need_descriptions) {
    if (!disk_shards_.empty()) {
        checked_io(disk_comm_, [&] { read_disk_headers(need_descriptions); });
        return;
    }
    const bool has_backing = !backing_aastore_path_.empty() || !backing_fasta_path_.empty();
    if (!name_offsets_.empty() && (!need_descriptions || !desc_offsets_.empty() || !has_backing)) {
        return;
    }
    if (!backing_fasta_path_.empty()) {
        load_headers_from_fasta_slice(threads, need_descriptions);
        return;
    }
    if (!backing_aastore_path_.empty()) {
        aastore::Store store(backing_aastore_path_);
        const bool has_nm = store.has_names();
        const bool has_ds = need_descriptions && store.has_descriptions();

        name_offsets_.assign(1, 0ULL);
        name_chars_.clear();
        desc_offsets_.clear();
        desc_chars_.clear();
        if (has_ds) desc_offsets_.push_back(0ULL);

        aastore::RecordFields fields = aastore::RecordFields::None;
        if (has_nm) fields = fields | aastore::RecordFields::Name;
        if (has_ds) fields = fields | aastore::RecordFields::Description;

        aastore::ReadOptions ro{};
        ro.threads = std::max<size_t>(1, threads);
        ro.input_sorted = true;

        constexpr uint64_t kStep = 65536;
        std::vector<aastore::SequenceId> ids;
        for (uint64_t off = backing_slice_begin_; off < backing_slice_end_; off += kStep) {
            const uint64_t end = std::min<uint64_t>(backing_slice_end_, off + kStep);
            ids.resize(static_cast<size_t>(end - off));
            for (size_t k = 0; k < ids.size(); ++k) ids[k] = off + k;

            if (has_nm || has_ds) {
                const aastore::RecordBatch rb = store.batch_get_records(ids, fields, ro);
                for (size_t k = 0; k < ids.size(); ++k) {
                    if (has_nm) {
                        const std::string_view nv = rb.name_view(k);
                        name_chars_.insert(name_chars_.end(), nv.begin(), nv.end());
                    } else {
                        const std::string s = std::to_string(ids[k]);
                        name_chars_.insert(name_chars_.end(), s.begin(), s.end());
                    }
                    name_offsets_.push_back(name_chars_.size());

                    if (has_ds) {
                        const std::string_view dv = rb.description_view(k);
                        desc_chars_.insert(desc_chars_.end(), dv.begin(), dv.end());
                        desc_offsets_.push_back(desc_chars_.size());
                    }
                }
            } else {
                for (size_t k = 0; k < ids.size(); ++k) {
                    const std::string s = std::to_string(ids[k]);
                    name_chars_.insert(name_chars_.end(), s.begin(), s.end());
                    name_offsets_.push_back(name_chars_.size());
                }
            }
        }
    }
}

void DistSeqStore::pull_names_for_gids(const MpiGrid& grid,
                                       const GlobalSeqId* sorted_unique_gids,
                                       size_t count,
                                       std::vector<std::string>& out_names,
                                       int omp_threads) const {
    PulledPackedSeqBatch nb;
    pull_names_batch_for_gids(grid, sorted_unique_gids, count, nb, omp_threads);

    out_names.resize(count);
    for (size_t i = 0; i < count; ++i) {
        out_names[i].assign(reinterpret_cast<const char*>(nb.packed_ptr(i)), nb.packed_size(i));
    }
}

void DistSeqStore::pull_names_batch_for_gids(const MpiGrid& grid,
                                             const GlobalSeqId* sorted_unique_gids,
                                             size_t count,
                                             PulledPackedSeqBatch& out_batch,
                                             int omp_threads) const {
    // Reuse `MpiGrid::pull_5bit_sequences` 2D relay-deduplicated transport directly on raw name bytes!
    grid.pull_5bit_sequences(
        sorted_unique_gids,
        count,
        [&](uint64_t lid, uint32_t& out_len, const uint8_t*& out_ptr, size_t& out_bytes) {
            const std::string_view sv = local_name(lid);
            out_len = static_cast<uint32_t>(sv.size());
            out_ptr = reinterpret_cast<const uint8_t*>(sv.data());
            out_bytes = sv.size();
        },
        out_batch,
        omp_threads);
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
