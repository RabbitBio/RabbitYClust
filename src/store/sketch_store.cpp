#include "yclust/store/sketch_store.hpp"

#include <fcntl.h>
#include <omp.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <stdexcept>
#include <string>

namespace yclust {

namespace {

void pwrite_all(int fd, const void* buf, size_t bytes, off_t offset) {
    const uint8_t* ptr = static_cast<const uint8_t*>(buf);
    size_t remaining = bytes;
    while (remaining > 0) {
        const size_t chunk = std::min<size_t>(remaining, 1ULL << 30);  // Max 1 GiB per syscall
        const ssize_t written = ::pwrite(fd, ptr, chunk, offset);
        if (written < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("pwrite failed: " + std::string(std::strerror(errno)));
        }
        ptr += written;
        offset += written;
        remaining -= static_cast<size_t>(written);
    }
}

void pread_all(int fd, void* buf, size_t bytes, off_t offset) {
    uint8_t* ptr = static_cast<uint8_t*>(buf);
    size_t remaining = bytes;
    while (remaining > 0) {
        const size_t chunk = std::min<size_t>(remaining, 1ULL << 30);
        const ssize_t got = ::pread(fd, ptr, chunk, offset);
        if (got < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("pread failed: " + std::string(std::strerror(errno)));
        }
        if (got == 0) {
            throw std::runtime_error("Unexpected EOF while reading sketch column");
        }
        ptr += got;
        offset += got;
        remaining -= static_cast<size_t>(got);
    }
}

}  // namespace

void SketchStoreIO::write_matrix(const std::filesystem::path& path, const SketchMatrix& matrix) {
    const int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) {
        throw std::runtime_error("Cannot open sketch file for writing: " + path.string());
    }

    try {
        pwrite_all(fd, &matrix.header, sizeof(SketchFileHeader), 0);
        const size_t col_bytes = static_cast<size_t>(matrix.header.num_sequences) * sizeof(PackedSketch);

        for (uint32_t c = 0; c < matrix.header.num_hashes; ++c) {
            const off_t col_off = static_cast<off_t>(sizeof(SketchFileHeader)) +
                                  static_cast<off_t>(c) * static_cast<off_t>(col_bytes);
            pwrite_all(fd, matrix.columns[c].data(), col_bytes, col_off);
        }
    } catch (...) {
        ::close(fd);
        throw;
    }
    ::close(fd);
}

SketchFileHeader SketchStoreIO::read_header(const std::filesystem::path& path) {
    const int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        throw std::runtime_error("Cannot open sketch file: " + path.string());
    }
    SketchFileHeader hdr{};
    try {
        pread_all(fd, &hdr, sizeof(SketchFileHeader), 0);
    } catch (...) {
        ::close(fd);
        throw;
    }
    ::close(fd);

    if (hdr.magic != SketchFileHeader::kMagic || hdr.version != SketchFileHeader::kVersion) {
        throw std::runtime_error("Invalid or incompatible sketch file header: " + path.string());
    }
    return hdr;
}

void SketchStoreIO::read_column(const std::filesystem::path& path,
                                uint32_t col_idx,
                                PackedSketch* dst,
                                uint64_t num_sequences,
                                size_t io_threads) {
    if (num_sequences == 0) return;
    const int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        throw std::runtime_error("Cannot open sketch file for column read: " + path.string());
    }

    const size_t col_bytes = static_cast<size_t>(num_sequences) * sizeof(PackedSketch);
    const off_t base_off = static_cast<off_t>(sizeof(SketchFileHeader)) +
                           static_cast<off_t>(col_idx) * static_cast<off_t>(col_bytes);

    const int nthreads = static_cast<int>(std::max<size_t>(1, io_threads));
    #ifdef POSIX_FADV_SEQUENTIAL
    ::posix_fadvise(fd, base_off, static_cast<off_t>(col_bytes), POSIX_FADV_SEQUENTIAL);
    #endif

    std::string err_msg;
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
        const uint64_t begin_idx = (num_sequences * static_cast<uint64_t>(tid)) / static_cast<uint64_t>(nt);
        const uint64_t end_idx   = (num_sequences * static_cast<uint64_t>(tid + 1)) / static_cast<uint64_t>(nt);
        if (end_idx > begin_idx) {
            try {
                pread_all(fd,
                          dst + begin_idx,
                          static_cast<size_t>(end_idx - begin_idx) * sizeof(PackedSketch),
                          base_off + static_cast<off_t>(begin_idx * sizeof(PackedSketch)));
            } catch (const std::exception& e) {
                #pragma omp critical
                {
                    if (err_msg.empty()) err_msg = e.what();
                }
            }
        }
    }
    ::close(fd);
    if (!err_msg.empty()) {
        throw std::runtime_error(err_msg);
    }
}

}  // namespace yclust
