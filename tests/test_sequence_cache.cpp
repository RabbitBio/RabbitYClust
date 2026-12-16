#include "yclust/mpi/sequence_cache.hpp"

#include <unistd.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace yclust::mpi;

namespace {

struct SparseFile {
    std::string path = (std::filesystem::temp_directory_path() / "yclust-cache-XXXXXX").string();
    int fd = ::mkstemp(path.data());
    SparseFile() {
        if (fd == -1) throw std::runtime_error("Cannot create sparse test file");
    }
    ~SparseFile() {
        ::close(fd);
        ::unlink(path.c_str());
    }
    void put(uint64_t pos, const void* src, size_t n) const {
        if (::pwrite(fd, src, n, pos) != static_cast<ssize_t>(n))
            throw std::runtime_error("Cannot write sparse test record");
    }
};

}  // namespace

int main() {
    // Only materialize the last record and the index entries consulted by
    // SequenceCache. Exercise >32-bit local and global IDs AND file offsets.
    SparseFile file;
    constexpr uint64_t local = (1ULL << 32) + 117;
    constexpr uint64_t n = local + 1;
    constexpr uint64_t begin = 33'000'000'000ULL;
    constexpr uint64_t offset = 9ULL << 30;
    constexpr uint64_t lengths = 72 + 8 * (n + 1);
    constexpr uint64_t overflow = lengths + 2 * n;
    constexpr uint32_t len = 1'800'013; // The record alone exceeds the page budget.
    const uint16_t sentinel = yclust::kLengthOverflowSentinel;
    std::string input(len, 'A');
    for (size_t i = 0; i < len; ++i) input[i] = "AXTVRIL*"[i % 8];
    std::vector<uint8_t> packed(DistSeqStore::packed_byte_length(len));
    DistSeqStore::pack_5bit_sequence(input, packed.data());
    const uint64_t bounds[] = {offset, offset + packed.size()};
    file.put(72 + local * 8, bounds, sizeof(bounds));
    file.put(lengths + 2 * local, &sentinel, sizeof(sentinel));
    file.put(overflow, &local, 8);
    file.put(overflow + 8, &len, 4);
    file.put(overflow + 12 + offset, packed.data(), packed.size());

    const std::vector<DistSeqStore::DiskShard> shards{
        {{}, 0, begin, 0, 0}, {{}, begin, begin, 0, 0},
        {file.path, begin, begin + n, bounds[1], 1}, {{}, begin + n, begin + n, 0, 0}};
    constexpr uint64_t budget = 1 << 20;
    SequenceCache cache(shards, budget);
    if (cache.capacity_bytes() > budget || cache.length(begin + local) != len)
        throw std::runtime_error("Wrong budget or overflow length");
    int mismatches = 0;
    #pragma omp parallel for num_threads(4) reduction(+:mismatches)
    for (int i = 0; i < 8; ++i) {
        std::string output(len, '?');
        cache.decode(begin + local, output.data());
        mismatches += output != input;
    }
    if (mismatches || cache.stats().bytes_read <= budget)
        throw std::runtime_error("Concurrent cache eviction check failed");
    try {
        cache.length(begin + n);
        throw std::runtime_error("Accepted an out-of-bounds ordinal");
    } catch (const std::out_of_range&) {}
    // Two shards with non-page-aligned tables. At 1 MiB all compact length
    // pages fit, the combined offset and length pages do not. Walk every
    // offset page, then recheck every length without any further fills.
    SparseFile first, second;
    constexpr uint64_t rows = 75003;
    constexpr uint64_t last = 72 + 8 * (rows + 1) + 2 * rows - 1;
    const uint8_t zero = 0;
    first.put(last, &zero, 1);
    second.put(last, &zero, 1);
    const std::vector<DistSeqStore::DiskShard> tables{
        {first.path, 0, rows, 0, 0}, {{}, rows, rows, 0, 0},
        {second.path, rows, 2 * rows, 0, 0}};
    SequenceCache split(tables, budget);
    char unused;
    for (uint64_t i = 0; i < 2 * rows; ++i) split.length(i);
    for (uint64_t i = 0; i < 2 * rows; i += 127) {
        if (split.decode(i, &unused)) throw std::runtime_error("Expected zero length");
    }
    const auto before = split.stats().reads;
    for (uint64_t i = 0; i < 2 * rows; ++i) {
        if (split.length(i)) throw std::runtime_error("Corrupt compact length");
    }
    if (split.stats().reads != before || split.capacity_bytes() > budget)
        throw std::runtime_error("Compact length page evicted or budget exceeded");
    std::cout << "Sparse cache test passed for ordinal " << begin + local
              << " and packed record starting at byte " << overflow + 12 + offset << '\n';
}
