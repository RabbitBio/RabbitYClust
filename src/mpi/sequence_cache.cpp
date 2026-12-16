#include "yclust/mpi/sequence_cache.hpp"

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/cache_profile.hpp"

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstring>
#include <mutex>
#include <shared_mutex>
#include <stdexcept>
#include <system_error>

namespace yclust::mpi {
namespace {

using Shard = DistSeqStore::DiskShard;
// Small pages limit read amplification for the scattered alignment stage.
constexpr size_t page_size = 1024;
constexpr size_t no_shard = SIZE_MAX;

// V1 has a fixed header, N+1 uint64 offsets, N compact lengths, then
// unsorted (uint64, uint32) overflow entries. Headers follow the payload.
struct Layout {
    static constexpr uint64_t offsets = 9 * sizeof(uint64_t);
    uint64_t lengths, overflow, packed, end;

    explicit Layout(const Shard& s)
        : lengths(offsets + (s.end - s.begin + 1) * 8),
          overflow(lengths + (s.end - s.begin) * 2),
          packed(overflow + s.overflow_count * 12), end(packed + s.packed_bytes) {}
};

// Handles are separate from page lifetimes. A job may have many more shards
// than available descriptors. Multiple readers can issue pread on one file.
struct Handle {
    std::shared_mutex mutex;
    int fd = -1;
    size_t shard = no_shard;
    ~Handle() { if (fd >= 0) ::close(fd); }

    bool read(size_t id, const Shard& file, uint64_t offset, uint8_t* dst, size_t n) {
        std::shared_lock lock(mutex);
        if (shard != id) {
            lock.unlock();
            std::unique_lock replace(mutex);
            const bool opened = shard != id;
            if (opened) {
                int next = ::open(file.path.c_str(), O_RDONLY | O_CLOEXEC);
                if (next < 0) throw std::system_error(errno, std::generic_category(), file.path.string());
                if (fd >= 0) ::close(fd);
                fd = next;
                shard = id;
            }
            read_exact(file, offset, dst, n);
            return opened;
        }
        read_exact(file, offset, dst, n);
        return false;
    }

    void read_exact(const Shard& file, uint64_t offset, uint8_t* dst, size_t n) const {
        while (n) {
            const auto count = ::pread(fd, dst, n, static_cast<off_t>(offset));
            if (count < 0 && errno == EINTR) continue;
            if (count < 0) throw std::system_error(errno, std::generic_category(), file.path.string());
            if (count == 0) throw std::runtime_error("Truncated cache file: " + file.path.string());
            dst += count;
            n -= count;
            offset += count;
        }
    }
};

struct Slot {
    std::mutex mutex;
    size_t shard = no_shard;
    uint64_t offset = 0;
    uint64_t reads = 0;
    uint64_t bytes = 0;
};

}  // namespace

struct SequenceCache::Impl {
    const std::vector<Shard>& files;
    CacheProfile* const profile;
    const size_t count;
    size_t index_count;
    struct Index {
        uint64_t base, length_base, first, limit;
    };
    std::vector<Index> indexes;
    size_t reserved_lengths = 0;
    std::unique_ptr<Slot[]> slots;
    std::unique_ptr<uint8_t[]> data;
    std::array<Handle, 64> handles;

    Impl(const std::vector<Shard>& shards, uint64_t budget, CacheProfile* stats)
        : files(shards), profile(stats), count(budget / (page_size + sizeof(Slot))),
          slots(new Slot[count]), data(new uint8_t[count * page_size]) {
        if (count < 2 || files.empty()) throw std::invalid_argument("Missing cache budget or shard files");
        // A sequential sketch scan must not continually evict the length and
        // offset tables. Map consecutive index pages into consecutive slots,
        // keeping at least a fifth of the slots for sequence data.
        uint64_t pages = 0, length_pages = 0;
        for (const auto& file : files) {
            const Layout layout(file);
            // The table is not page aligned. Include both boundary pages,
            // even when an offset or payload shares the same page.
            const uint64_t first = layout.lengths / page_size;
            const uint64_t limit = file.begin == file.end ? first :
                (layout.overflow + page_size - 1) / page_size;
            indexes.push_back({pages, length_pages, first, limit});
            length_pages += limit - first;
            pages += (layout.packed + page_size - 1) / page_size;
        }
        index_count = std::min<uint64_t>(count * 4 / 5, pages);
        // Offsets and compact lengths previously evicted one another even
        // when all length pages fit. Reserve slots only when this protects
        // every compact length and leaves at least half for other metadata.
        // No extra page buffers, preload, or change to the payload budget.
        if (pages > index_count && length_pages <= index_count / 2)
            reserved_lengths = length_pages;
    }

    size_t index_slot(size_t id, uint64_t page) const noexcept {
        const auto& idx = indexes[id];
        if (!reserved_lengths) return (idx.base + page) % index_count;
        if (page >= idx.first && page < idx.limit)
            return idx.length_base + (page - idx.first);
        const auto skip = page < idx.first ? 0 : idx.limit - idx.first;
        return reserved_lengths +
            (idx.base - idx.length_base + page - skip) % (index_count - reserved_lengths);
    }

    size_t locate(uint64_t ordinal) const {
        const auto it = std::upper_bound(files.begin(), files.end(), ordinal,
            [](uint64_t id, const Shard& s) { return id < s.end; });
        if (it == files.end() || ordinal < it->begin) throw std::out_of_range("Invalid disk ordinal");
        return static_cast<size_t>(it - files.begin());
    }

    // The page and its key are protected by the same lock, including on a
    // miss. No nested slot locks, even for a record larger than the cache.
    void read(size_t id, uint64_t offset, void* dest, size_t n) {
        const auto& file = files[id];
        const Layout layout(file);
        const uint64_t end = layout.end;
        if (offset > end || n > end - offset) throw std::runtime_error("Invalid shard byte range");
        auto* dst = static_cast<uint8_t*>(dest);
        while (n) {
            const size_t first = offset % page_size;
            const uint64_t start = offset - first;
            const size_t len = std::min(n, page_size - first);
            const size_t index = start < layout.packed
                ? index_slot(id, start / page_size)
                : index_count + (start / page_size + id * 0x9e3779b97f4a7c15ULL) % (count - index_count);
            auto& slot = slots[index];
            auto* page = data.get() + index * page_size;
            size_t bytes = 0;
            bool opened = false;
            {
                std::lock_guard guard(slot.mutex);
                if (slot.shard != id || slot.offset != start) {
                    slot.shard = no_shard;
                    bytes = std::min<uint64_t>(page_size, end - start);
                    opened = handles[id % handles.size()].read(id, file, start, page, bytes);
                    slot.offset = start;
                    slot.shard = id;
                    slot.bytes += bytes;
                    ++slot.reads;
                }
                std::memcpy(dst, page + first, len);
            }
            if (profile) profile->page(start < layout.packed, bytes, opened);
            dst += len;
            offset += len;
            n -= len;
        }
    }

    uint32_t length(size_t id, uint64_t local) {
        const auto& file = files[id];
        const Layout layout(file);
        uint16_t compact;
        read(id, layout.lengths + local * 2, &compact, sizeof(compact));
        if (compact != kLengthOverflowSentinel) return compact;

        // Legacy files write an unordered_map. Scan only on the sentinel,
        // with bounded scratch even if the overflow table is itself huge.
        uint8_t entries[128 * 12];
        for (uint64_t i = 0; i < file.overflow_count; i += 128) {
            const size_t bytes = std::min<uint64_t>(128, file.overflow_count - i) * 12;
            read(id, layout.overflow + i * 12, entries, bytes);
            for (size_t pos = 0; pos < bytes; pos += 12) {
                uint64_t lid;
                std::memcpy(&lid, entries + pos, 8);
                if (lid == local) {
                    uint32_t length;
                    std::memcpy(&length, entries + pos + 8, 4);
                    return length;
                }
            }
        }
        throw std::runtime_error("Missing overflow length in: " + file.path.string());
    }
};

SequenceCache::SequenceCache(const std::vector<Shard>& shards, uint64_t budget, CacheProfile* profile)
    : impl_(std::make_unique<Impl>(shards, budget, profile)) {}
SequenceCache::~SequenceCache() = default;

uint32_t SequenceCache::length(uint64_t ordinal) const {
    const auto id = impl_->locate(ordinal);
    return impl_->length(id, ordinal - impl_->files[id].begin);
}

uint32_t SequenceCache::decode(uint64_t ordinal, char* dst) const {
    const auto id = impl_->locate(ordinal);
    const auto& file = impl_->files[id];
    const auto local = ordinal - file.begin;
    const uint32_t length = impl_->length(id, local);
    uint32_t remaining = length;
    uint64_t bounds[2];
    impl_->read(id, Layout::offsets + local * 8, bounds, sizeof(bounds));
    if (bounds[1] > file.packed_bytes || bounds[0] > bounds[1] ||
        bounds[1] - bounds[0] != DistSeqStore::packed_byte_length(remaining))
        throw std::runtime_error("Invalid packed record in: " + file.path.string());
    uint64_t offset = Layout(file).packed + bounds[0];
    // Chunk on groups of eight residues to keep the next byte aligned.
    constexpr uint32_t chunk = 4096;
    uint8_t packed[DistSeqStore::packed_byte_length(chunk)];
    while (remaining) {
        const auto len = std::min(remaining, chunk);
        const size_t bytes = DistSeqStore::packed_byte_length(len);
        impl_->read(id, offset, packed, bytes);
        DistSeqStore::unpack_5bit_sequence(packed, len, dst);
        offset += bytes;
        dst += len;
        remaining -= len;
    }
    return length;
}

uint64_t SequenceCache::capacity_bytes() const noexcept {
    return impl_->count * (page_size + sizeof(Slot));
}

SequenceCache::Stats SequenceCache::stats() const noexcept {
    Stats result{};
    for (size_t i = 0; i < impl_->count; ++i) {
        const auto& slot = impl_->slots[i];
        result.resident_pages += slot.shard != no_shard;
        result.reads += slot.reads;
        result.bytes_read += slot.bytes;
    }
    return result;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
