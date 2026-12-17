#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_store.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

namespace yclust::mpi {

// A partition lives through every filter wave. The grid concatenates byte
// ranges without preserving source boundaries, so each sender frames its
// thread slices independently. Frame = header, then (packet, optional 5-bit
// slice) pairs. Neither the header nor a packet needs to be aligned.
class BucketPush {
    struct Header {
        uint64_t bytes;
        uint32_t count, payload;
    };
    struct Frame {
        Header header;
        const uint8_t* data;
        size_t first;
    };
    struct Slot {
        uint64_t id;
        const uint8_t* data;
        uint32_t length;
    };

    const MpiGrid& grid_;
    const DistSeqStore& input_;
    std::vector<uint8_t> send_;
    std::vector<std::vector<uint8_t>> buffers_;
    std::vector<Frame> frames_;
    size_t entries_ = 0, pushed_ = 0, capacity_ = 0;
    std::unique_ptr<Slot[]> index_;

    size_t home(uint64_t id) const noexcept {
        const uint64_t hash = id * 0x9e3779b97f4a7c15ULL;
        return static_cast<size_t>((__uint128_t(hash) * capacity_) >> 64);
    }

    // Each input contributes at most once per partition. No lookup starts
    // until all inserters join, so only the slot claim needs to be atomic.
    bool insert(uint64_t id, const uint8_t* data, uint32_t length) noexcept {
        size_t i = home(id);
        for (;;) {
            uint64_t empty = UINT64_MAX;
            if (__atomic_compare_exchange_n(&index_[i].id, &empty, id, false,
                                            __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                index_[i].data = data;
                index_[i].length = length;
                return true;
            }
            if (empty == id) return false;
            if (++i == capacity_) i = 0;
        }
    }

public:
    std::vector<uint8_t> destinations;  // Receiver cannot read this input shard via shared memory.
    uint64_t records = 0, packed_bytes = 0;

    BucketPush(const MpiGrid& grid, const DistSeqStore& input)
        : grid_(grid), input_(input), destinations(grid.size()) {}

    void clear() noexcept {
        capacity_ = entries_ = pushed_ = 0;
        index_.reset();
        frames_.clear();
        buffers_.clear();
    }

    bool find(uint64_t id, const uint8_t*& data, uint32_t& length) const noexcept {
        if (!capacity_) return false;
        size_t i = home(id);
        while (index_[i].id != UINT64_MAX) {
            if (index_[i].id == id) {
                data = index_[i].data;
                length = index_[i].length;
                return true;
            }
            if (++i == capacity_) i = 0;
        }
        return false;
    }

    size_t payload(int dst, uint32_t length) const noexcept {
        return destinations[dst] ? DistSeqStore::packed_byte_length(length) : 0;
    }

    template<class Packet, class Owner, class Real>
    void route(const Packet* rows, size_t count, Owner owner, Real real, int threads) {
        const size_t peers = grid_.size();
        const int slices = count >= 16384 ? threads : 1;
        std::vector<uint64_t> sizes(peers);
        checked_io(grid_.comm(), [&] {
            std::vector<Header> blocks(slices * peers);
            std::vector<size_t> cursor(slices * peers);
            #pragma omp parallel for num_threads(slices) if(slices > 1)
            for (int t = 0; t < slices; ++t) {
                auto* block = blocks.data() + t * peers;
                for (size_t i = count*t/slices; i < count*(t+1)/slices; ++i) {
                    const int dst = owner(rows[i]);
                    auto& h = block[dst];
                    ++h.count;
                    h.bytes += sizeof(Packet) + payload(dst, rows[i].length);
                }
            }
            size_t total = 0;
            for (size_t r = 0; r < peers; ++r) {
                const auto start = total;
                for (int t = 0; t < slices; ++t) {
                    auto& h = blocks[t*peers+r];
                    if (!h.count) continue;
                    h.payload = destinations[r];
                    cursor[t*peers+r] = total;
                    total += sizeof(Header) + h.bytes;
                }
                sizes[r] = total - start;
            }
            send_.resize(total);
            int bad = 0;
            #pragma omp parallel for num_threads(slices) reduction(|:bad) if(slices > 1)
            for (int t = 0; t < slices; ++t) {
                auto* pos = cursor.data() + t*peers;
                for (size_t r = 0; r < peers; ++r) {
                    const auto& h = blocks[t*peers+r];
                    if (!h.count) continue;
                    std::memcpy(send_.data()+pos[r], &h, sizeof(h));
                    pos[r] += sizeof(h);
                }
                for (size_t i = count*t/slices; i < count*(t+1)/slices; ++i) {
                    const auto& x = rows[i];
                    const int dst = owner(x);
                    auto& off = pos[dst];
                    std::memcpy(send_.data()+off, &x, sizeof(x));
                    off += sizeof(x);
                    if (!destinations[dst]) continue;
                    const uint8_t* data;
                    uint32_t length;
                    size_t bytes;
                    input_.packed_slice(real(x)-input_.global_id_offset(), length, data, bytes);
                    if (length != x.length || bytes != DistSeqStore::packed_byte_length(x.length)) {
                        bad = 1;
                        break;
                    }
                    if (bytes) std::memcpy(send_.data()+off, data, bytes);
                    off += bytes;
                }
            }
            if (bad) throw std::runtime_error("Bucket length differs from packed input");
        });

        // Keep receive buffers in place. Sorting only moves the usual LSH
        // entries and the lookup table points directly into these buffers.
        auto& buf = buffers_.emplace_back();
        grid_.route_2d_variable_bytes(sizes, send_.data(), buf, threads);
        checked_io(grid_.comm(), [&] {
            for (size_t off = 0; off < buf.size();) {
                Header h;
                if (sizeof(h) > buf.size()-off) throw std::runtime_error("Truncated bucket header");
                std::memcpy(&h, buf.data()+off, sizeof(h));
                off += sizeof(h);
                const auto meta = h.count * sizeof(Packet);
                if (!h.count || h.bytes > buf.size()-off || h.bytes < meta ||
                    h.payload > 1 || (!h.payload && h.bytes != meta))
                    throw std::runtime_error("Invalid bucket push frame");
                frames_.push_back({h, buf.data()+off, entries_});
                entries_ += h.count;
                if (h.payload) {
                    pushed_ += h.count;
                    packed_bytes += h.bytes - meta;
                }
                off += h.bytes;
            }
        });
    }

    template<class Packet, class Real, class Entry>
    void unpack(Real real, std::vector<Entry>& out, int threads) {
        std::vector<uint8_t>().swap(send_);
        checked_io(grid_.comm(), [&] {
            out.resize(entries_);
            records += pushed_;
            if (pushed_) {
                capacity_ = pushed_ * 2;
                index_.reset(new Slot[capacity_]);
                #pragma omp parallel for num_threads(threads) if(capacity_ >= 65536)
                for (size_t i = 0; i < capacity_; ++i) index_[i].id = UINT64_MAX;
            }
            int bad = 0;
            #pragma omp parallel for schedule(dynamic,1) num_threads(threads) reduction(|:bad) if(entries_ >= 16384)
            for (size_t j = 0; j < frames_.size(); ++j) {
                const auto& f = frames_[j];
                const uint8_t* p = f.data;
                const uint8_t* end = p + f.header.bytes;
                for (size_t i = 0; i < f.header.count; ++i) {
                    Packet x;
                    if (size_t(end-p) < sizeof(x)) { bad = 1; break; }
                    std::memcpy(&x, p, sizeof(x));
                    p += sizeof(x);
                    const auto id = real(x);
                    out[f.first+i] = {x.packed >> 16, x.sub, id, x.length, static_cast<uint16_t>(x.packed)};
                    if (!f.header.payload) continue;
                    const size_t n = DistSeqStore::packed_byte_length(x.length);
                    if (size_t(end-p) < n || !insert(id, p, x.length)) { bad = 1; break; }
                    p += n;
                }
                bad |= p != end;
            }
            if (bad) throw std::runtime_error("Invalid or duplicate pushed sequence");
        });
    }
};

}  // namespace yclust::mpi

#endif
