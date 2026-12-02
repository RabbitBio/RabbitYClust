#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <new>
#include <stdexcept>
#include <vector>

namespace yclust {

// Cache-line / AVX-512 (64-byte) aligned bump-pointer scratch arena.
// Designed for per-thread reuse across millions of buckets & banded alignments with ZERO malloc/free
// in hot loops.
class ScratchArena {
public:
    static constexpr size_t kAlignment = 64;

    explicit ScratchArena(size_t initial_bytes = 4ULL * 1024 * 1024) {
        if (initial_bytes > 0) {
            reserve_capacity(initial_bytes);
        }
    }

    ~ScratchArena() {
        std::free(buffer_);
    }

    ScratchArena(const ScratchArena&) = delete;
    ScratchArena& operator=(const ScratchArena&) = delete;

    ScratchArena(ScratchArena&& other) noexcept
        : buffer_(other.buffer_),
          capacity_(other.capacity_),
          offset_(other.offset_),
          high_water_mark_(other.high_water_mark_) {
        other.buffer_ = nullptr;
        other.capacity_ = 0;
        other.offset_ = 0;
        other.high_water_mark_ = 0;
    }

    ScratchArena& operator=(ScratchArena&& other) noexcept {
        if (this != &other) {
            std::free(buffer_);
            buffer_ = other.buffer_;
            capacity_ = other.capacity_;
            offset_ = other.offset_;
            high_water_mark_ = other.high_water_mark_;
            other.buffer_ = nullptr;
            other.capacity_ = 0;
            other.offset_ = 0;
            other.high_water_mark_ = 0;
        }
        return *this;
    }

    // Rewind arena in 1 instruction (O(1), zero memory deallocation).
    void reset() noexcept {
        offset_ = 0;
    }

    // Save/restore checkpoint for nested temporary scopes within the same thread.
    size_t checkpoint() const noexcept { return offset_; }
    void rewind(size_t saved_offset) noexcept {
        if (saved_offset <= offset_) {
            offset_ = saved_offset;
        }
    }

    template <typename T>
    T* allocate(size_t count, size_t align = alignof(T)) {
        if (count == 0) return nullptr;
        const size_t eff_align = (align < kAlignment) ? kAlignment : align;
        const size_t aligned_off = (offset_ + eff_align - 1) & ~(eff_align - 1);
        const size_t bytes = count * sizeof(T);
        const size_t next_off = aligned_off + bytes;

        if (next_off > capacity_) {
            // Grow geometrically only if checkpoint is at 0; if mid-frame, throw if pointers would invalidate
            if (offset_ != 0) {
                throw std::bad_alloc();
            }
            size_t new_cap = capacity_ ? capacity_ : 16384ULL;
            while (new_cap < next_off) new_cap *= 2;
            reserve_capacity(new_cap);
            return allocate<T>(count, align);
        }

        T* ptr = reinterpret_cast<T*>(buffer_ + aligned_off);
        offset_ = next_off;
        if (offset_ > high_water_mark_) {
            high_water_mark_ = offset_;
        }
        return ptr;
    }

    // Pre-ensure total capacity before entering a multi-allocation scope so no reallocation can occur.
    void ensure_capacity(size_t min_bytes) {
        if (min_bytes <= capacity_) return;
        if (offset_ != 0) {
            throw std::logic_error("ScratchArena::ensure_capacity must be called at offset 0");
        }
        size_t new_cap = capacity_ ? capacity_ : 16384ULL;
        while (new_cap < min_bytes) new_cap *= 2;
        reserve_capacity(new_cap);
    }

    size_t capacity() const noexcept { return capacity_; }
    size_t used_bytes() const noexcept { return offset_; }
    size_t high_water_mark() const noexcept { return high_water_mark_; }

private:
    void reserve_capacity(size_t bytes) {
        const size_t aligned_bytes = (bytes + kAlignment - 1) & ~(kAlignment - 1);
        void* new_buf = nullptr;
        if (posix_memalign(&new_buf, kAlignment, aligned_bytes) != 0 || !new_buf) {
            throw std::bad_alloc();
        }
        std::free(buffer_);
        buffer_ = static_cast<uint8_t*>(new_buf);
        capacity_ = aligned_bytes;
        offset_ = 0;
    }

    uint8_t* buffer_ = nullptr;
    size_t capacity_ = 0;
    size_t offset_ = 0;
    size_t high_water_mark_ = 0;
};

}  // namespace yclust
