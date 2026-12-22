#include "store_io.hpp"
#include "aastore/direct_io.hpp"

#include "codec.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

namespace aastore {
namespace direct_io {

bool enabled() {
    static const bool direct = [] {
        const char* value = std::getenv("YCLUST_AA_DIRECT");
        return value && std::strcmp(value, "1") == 0;
    }();
    return direct;
}

namespace {

// Only account transitions under this lock. No read, allocation or memcpy
// is performed while holding it.
struct Timeline {
    std::mutex lock;
    Clock::time_point last = Clock::now();
    size_t readers = 0;
    size_t workers = 0;
    Stats stats;

    void advance() {
        const auto now = Clock::now();
        const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
            now - last).count();
        last = now;
        if (readers) stats.active_ns += ns;
        if (workers) stats.compute_ns += ns;
        if (readers && workers) stats.overlap_ns += ns;
    }
};

Timeline& timeline() {
    static Timeline t;
    return t;
}

ssize_t timed_read(int descriptor, void* buffer, size_t bytes, off_t offset) {
    auto& t = timeline();
    {
        std::lock_guard<std::mutex> guard(t.lock);
        t.advance();
        ++t.readers;
    }
    const ssize_t n = ::pread(descriptor, buffer, bytes, offset);
    const int error = errno;
    {
        std::lock_guard<std::mutex> guard(t.lock);
        t.advance();
        --t.readers;
        ++t.stats.calls;
        if (n > 0) t.stats.bytes += static_cast<uint64_t>(n);
    }
    if (n < 0) errno = error;
    return n;
}

// AAStore ranges, IDs and destination buffers need not be page-aligned.
// Bound each thread's scratch independent of the size of the request.
void read_aligned(int descriptor, void* output, uint64_t bytes, uint64_t offset) {
    constexpr size_t page = 4096;
    constexpr size_t limit = 2 * 1024 * 1024;
    thread_local std::unique_ptr<void, decltype(&std::free)> scratch(nullptr, std::free);
    thread_local size_t capacity = 0;
    auto* dst = static_cast<char*>(output);
    while (bytes) {
        const size_t skip = offset % page;
        const size_t take = static_cast<size_t>(std::min<uint64_t>(bytes, limit - skip));
        const size_t span = ((skip + take + page - 1) / page) * page;
        if (capacity < span) {
            void* ptr = nullptr;
            const size_t next = std::max(span, std::min(limit, 2 * capacity));
            if (::posix_memalign(&ptr, page, next)) throw std::bad_alloc();
            scratch.reset(ptr);
            capacity = next;
        }
        const auto n = timed_read(descriptor, scratch.get(), span,
                                  static_cast<off_t>(offset - skip));
        if (n < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("O_DIRECT pread packed.bin failed: " +
                                     std::string(std::strerror(errno)));
        }
        // The last page can be short at EOF. Never copy bytes beyond
        // the kernel's return value, even after a partial read.
        if (static_cast<size_t>(n) <= skip) {
            throw std::runtime_error("short direct read from packed.bin");
        }
        const size_t copied = std::min(take, static_cast<size_t>(n) - skip);
        std::memcpy(dst, static_cast<const char*>(scratch.get()) + skip, copied);
        offset += copied;
        dst += copied;
        bytes -= copied;
    }
}

}  // namespace

Stats snapshot() {
    auto& t = timeline();
    std::lock_guard<std::mutex> guard(t.lock);
    t.advance();
    return t.stats;
}

void begin_compute() {
    auto& t = timeline();
    std::lock_guard<std::mutex> guard(t.lock);
    t.advance();
    ++t.workers;
}

void end_compute() {
    auto& t = timeline();
    std::lock_guard<std::mutex> guard(t.lock);
    t.advance();
    if (t.workers == 0) throw std::logic_error("unbalanced compute interval");
    --t.workers;
}

}  // namespace direct_io

namespace {

constexpr uint64_t kMinPreloadBytesPerThread = 64ULL * 1024ULL * 1024ULL;
constexpr uint64_t kPreloadChunkBytes = 16ULL * 1024ULL * 1024ULL;

struct ParallelPreadContext {
    int descriptor = -1;
    char* output = nullptr;
    uint64_t bytes = 0;
    uint64_t offset = 0;
    size_t worker_count = 1;
    bool discard_source_cache = false;
    std::atomic<uint64_t> next_chunk{0};
    std::vector<std::exception_ptr>* errors = nullptr;
};

void discard_pread_cache(const ParallelPreadContext* ctx,
                         uint64_t begin, uint64_t size) {
#ifdef POSIX_FADV_DONTNEED
    if (ctx->discard_source_cache) {
        (void)::posix_fadvise(
            ctx->descriptor, static_cast<off_t>(ctx->offset + begin),
            static_cast<off_t>(size), POSIX_FADV_DONTNEED);
    }
#else
    (void)ctx;
    (void)begin;
    (void)size;
#endif
}

void parallel_pread_worker(ParallelPreadContext* ctx,
                           size_t worker) noexcept {
    try {
        if (ctx->discard_source_cache) {
            while (true) {
                const uint64_t begin = ctx->next_chunk.fetch_add(
                    kPreloadChunkBytes, std::memory_order_relaxed);
                if (begin >= ctx->bytes) break;
                const uint64_t chunk =
                    std::min(kPreloadChunkBytes, ctx->bytes - begin);
                pread_exact(ctx->descriptor, ctx->output + begin, chunk,
                            ctx->offset + begin);
                discard_pread_cache(ctx, begin, chunk);
            }
            return;
        }
        const uint64_t begin = ctx->bytes * worker / ctx->worker_count;
        const uint64_t end =
            ctx->bytes * (worker + 1) / ctx->worker_count;
        pread_exact(ctx->descriptor, ctx->output + begin, end - begin,
                    ctx->offset + begin);
    } catch (...) {
        (*ctx->errors)[worker] = std::current_exception();
    }
}

}  // namespace

uint64_t elapsed_ns(Clock::time_point start) {
    return static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            Clock::now() - start).count());
}

void pread_exact(int descriptor, void* output, uint64_t bytes,
                 uint64_t offset) {
    if (direct_io::enabled()) {
        direct_io::read_aligned(descriptor, output, bytes, offset);
        return;
    }
    char* destination = static_cast<char*>(output);
    uint64_t completed = 0;
    while (completed < bytes) {
        const size_t chunk = static_cast<size_t>(std::min<uint64_t>(
            bytes - completed,
            static_cast<uint64_t>(std::numeric_limits<ssize_t>::max())));
        const ssize_t result = ::pread(
            descriptor, destination + completed, chunk,
            static_cast<off_t>(offset + completed));
        if (result < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(
                "pread packed.bin failed: " +
                std::string(std::strerror(errno)));
        }
        if (result == 0) throw std::runtime_error("short read from packed.bin");
        completed += static_cast<uint64_t>(result);
    }
}

void pread_exact_parallel(int descriptor, void* output, uint64_t bytes,
                          uint64_t offset, size_t thread_count,
                          bool discard_source_cache) {
    std::vector<std::exception_ptr> errors;
    ParallelPreadContext ctx;
    ctx.descriptor = descriptor;
    ctx.output = static_cast<char*>(output);
    ctx.bytes = bytes;
    ctx.offset = offset;
    ctx.discard_source_cache = discard_source_cache;
    ctx.errors = &errors;
    if (thread_count <= 1 || bytes < 2 * kMinPreloadBytesPerThread) {
        uint64_t begin = 0;
        while (begin < bytes) {
            const uint64_t chunk = discard_source_cache
                ? std::min(kPreloadChunkBytes, bytes - begin)
                : bytes - begin;
            pread_exact(descriptor, static_cast<char*>(output) + begin,
                        chunk, offset + begin);
            discard_pread_cache(&ctx, begin, chunk);
            begin += chunk;
        }
        return;
    }
    const size_t workers = std::min<size_t>(
        thread_count,
        static_cast<size_t>(bytes / kMinPreloadBytesPerThread));
    if (workers <= 1) {
        pread_exact(descriptor, output, bytes, offset);
        return;
    }

    std::vector<std::thread> threads;
    ThreadJoinGuard join_guard(threads);
    errors.resize(workers);
    threads.reserve(workers - 1);
    ctx.worker_count = workers;
    for (size_t worker = 1; worker < workers; ++worker) {
        threads.emplace_back(parallel_pread_worker, &ctx, worker);
    }
    parallel_pread_worker(&ctx, 0);
    join_guard.join_all();
    for (const std::exception_ptr& error : errors) {
        if (error) std::rethrow_exception(error);
    }
}

uint64_t file_size(int descriptor) {
    const off_t end = ::lseek(descriptor, 0, SEEK_END);
    if (end < 0) throw std::runtime_error("cannot size packed.bin");
    return static_cast<uint64_t>(end);
}

void decode_request_from_extent(const SequenceRequest& request,
                                const uint8_t* packed,
                                uint64_t packed_begin,
                                uint64_t packed_end,
                                char* output,
                                bool terminate_output) {
    if (request.length == 0) {
        if (terminate_output) output[0] = '\0';
        return;
    }

    const uint64_t aligned_start = request.start & ~uint64_t{7};
    const uint64_t decode_base = aligned_start / 8 * 5;
    const uint64_t required_end = packed_bytes_for_residues(
        request.start + request.length);
    if (decode_base < packed_begin || required_end > packed_end ||
        decode_base >= packed_end) {
        throw std::runtime_error("decode extent escaped packed range");
    }
    decode_packed_5bit_range(
        packed + static_cast<size_t>(decode_base - packed_begin),
        request.start - aligned_start, request.length, output);
    if (terminate_output) output[request.length] = '\0';
}

}  // namespace aastore
