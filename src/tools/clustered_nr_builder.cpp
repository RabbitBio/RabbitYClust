#include "yclust/tools/clustered_nr_builder.hpp"

#include <fcntl.h>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace yclust::tools {

namespace {

constexpr uint64_t kInvalidRecIdx = std::numeric_limits<uint64_t>::max();
constexpr uint32_t kInvalidCid    = std::numeric_limits<uint32_t>::max();
constexpr int32_t  kUnsetScore    = std::numeric_limits<int32_t>::min();

uint64_t hash64_str(std::string_view sv) noexcept {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : sv) {
        h ^= static_cast<uint64_t>(c);
        h *= 1099511628211ULL;
    }
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return h;
}

uint16_t fp16_str(std::string_view sv) noexcept {
    const uint64_t h = hash64_str(sv);
    return static_cast<uint16_t>((h ^ (h >> 16)) & 0xFFFFu);
}

bool has_gzip_ext(const std::filesystem::path& p) {
    const std::string s = p.filename().string();
    return s.size() >= 3 && s.compare(s.size() - 3, 3, ".gz") == 0;
}

void pread_exact_fd(int fd, void* dst, size_t count, uint64_t offset, const std::string& path_str) {
    uint8_t* out = static_cast<uint8_t*>(dst);
    size_t done = 0;
    while (done < count) {
        const ssize_t n = ::pread(fd, out + done, std::min<size_t>(count - done, 1ULL << 29),
                                  static_cast<off_t>(offset + done));
        if (n < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("pread failed on " + path_str + ": " + std::strerror(errno));
        }
        if (n == 0) {
            throw std::runtime_error("Unexpected EOF during pread on " + path_str);
        }
        done += static_cast<size_t>(n);
    }
}

void fwrite_exact_fp(FILE* fp, const void* src, size_t bytes, const std::string& path_str) {
    if (bytes == 0) return;
    if (std::fwrite(src, 1, bytes, fp) != bytes) {
        throw std::runtime_error("Failed writing output file: " + path_str);
    }
}

// Non-relocating paged string pool (`16 MiB` slabs): returned `StringRef` & `std::string_view` never invalidate!
struct StringRef {
    uint32_t block = 0;
    uint32_t offset = 0;
    uint32_t length = 0;
};

class StringSlabPool {
public:
    static constexpr size_t kSlabBytes = 16ULL << 20;

    StringRef intern_copy(std::string_view sv) {
        if (sv.empty()) return StringRef{0u, 0u, 0u};
        if (sv.size() > kSlabBytes) {
            const uint32_t blk = static_cast<uint32_t>(blocks_.size());
            std::unique_ptr<char[]> huge(new char[sv.size()]);
            std::memcpy(huge.get(), sv.data(), sv.size());
            blocks_.push_back(std::move(huge));
            cur_block_ = UINT32_MAX;
            cur_used_ = kSlabBytes;
            return StringRef{blk, 0u, static_cast<uint32_t>(sv.size())};
        }
        if (cur_block_ == UINT32_MAX || cur_used_ + sv.size() > kSlabBytes) {
            cur_block_ = static_cast<uint32_t>(blocks_.size());
            blocks_.emplace_back(new char[kSlabBytes]);
            cur_used_ = 0;
        }
        char* dst = blocks_[cur_block_].get() + cur_used_;
        std::memcpy(dst, sv.data(), sv.size());
        const StringRef ref{cur_block_, static_cast<uint32_t>(cur_used_), static_cast<uint32_t>(sv.size())};
        cur_used_ += sv.size();
        return ref;
    }

    std::string_view view(StringRef ref) const noexcept {
        if (ref.length == 0u) return {};
        return std::string_view(blocks_[ref.block].get() + ref.offset, ref.length);
    }

private:
    std::vector<std::unique_ptr<char[]>> blocks_;
    uint32_t cur_block_ = UINT32_MAX;
    size_t cur_used_ = kSlabBytes;
};

// Open-addressing `string_view -> uint32_t` map backed by `StringSlabPool`.
class AccessionIdMap {
public:
    explicit AccessionIdMap(size_t initial_pow2 = 1ULL << 16) {
        size_t cap = 16u;
        while (cap < initial_pow2) cap <<= 1u;
        slots_.assign(cap, kInvalidCid);
        mask_ = cap - 1u;
    }

    uint32_t get_or_insert(std::string_view acc, StringSlabPool& pool, bool& out_inserted) {
        if ((refs_.size() + 1u) * 10u >= slots_.size() * 7u) {
            rehash(slots_.size() * 2u, pool);
        }
        const uint64_t h = hash64_str(acc);
        size_t idx = static_cast<size_t>(h & mask_);
        while (slots_[idx] != kInvalidCid) {
            const uint32_t id = slots_[idx];
            if (pool.view(refs_[id]) == acc) {
                out_inserted = false;
                return id;
            }
            idx = (idx + 1u) & mask_;
        }
        const uint32_t new_id = static_cast<uint32_t>(refs_.size());
        refs_.push_back(pool.intern_copy(acc));
        slots_[idx] = new_id;
        out_inserted = true;
        return new_id;
    }

    uint32_t find(std::string_view acc, const StringSlabPool& pool) const noexcept {
        if (refs_.empty()) return kInvalidCid;
        const uint64_t h = hash64_str(acc);
        size_t idx = static_cast<size_t>(h & mask_);
        while (slots_[idx] != kInvalidCid) {
            const uint32_t id = slots_[idx];
            if (pool.view(refs_[id]) == acc) return id;
            idx = (idx + 1u) & mask_;
        }
        return kInvalidCid;
    }

    size_t size() const noexcept { return refs_.size(); }
    StringRef ref_of(uint32_t id) const noexcept { return refs_[id]; }

private:
    void rehash(size_t new_cap, const StringSlabPool& pool) {
        std::vector<uint32_t> next_slots(new_cap, kInvalidCid);
        const uint64_t next_mask = new_cap - 1u;
        for (uint32_t id = 0; id < static_cast<uint32_t>(refs_.size()); ++id) {
            const uint64_t h = hash64_str(pool.view(refs_[id]));
            size_t idx = static_cast<size_t>(h & next_mask);
            while (next_slots[idx] != kInvalidCid) idx = (idx + 1u) & next_mask;
            next_slots[idx] = id;
        }
        slots_.swap(next_slots);
        mask_ = next_mask;
    }

    std::vector<uint32_t> slots_;
    std::vector<StringRef> refs_;
    uint64_t mask_ = 0;
};

// Unordered fallback `member_acc -> cid` hash table (only allocated if external out-of-order TSV is supplied!).
class UnorderedMemberMap {
public:
    void reserve(size_t expected_items) {
        size_t cap = 1024u;
        while (cap * 7u < (expected_items + 16u) * 10u) cap <<= 1u;
        entries_.assign(cap, Entry{});
        mask_ = cap - 1u;
    }

    void insert(std::string_view mem_acc, uint32_t cid, StringSlabPool& pool) {
        if (entries_.empty()) reserve(1024u);
        if ((count_ + 1u) * 10u >= entries_.size() * 7u) {
            rehash(entries_.size() * 2u, pool);
        }
        const uint64_t h = hash64_str(mem_acc);
        size_t idx = static_cast<size_t>(h & mask_);
        while (entries_[idx].cid != kInvalidCid) {
            if (pool.view(entries_[idx].acc_ref) == mem_acc) {
                entries_[idx].cid = cid;
                return;
            }
            idx = (idx + 1u) & mask_;
        }
        entries_[idx] = Entry{pool.intern_copy(mem_acc), cid};
        ++count_;
    }

    uint32_t find(std::string_view mem_acc, const StringSlabPool& pool) const noexcept {
        if (entries_.empty()) return kInvalidCid;
        const uint64_t h = hash64_str(mem_acc);
        size_t idx = static_cast<size_t>(h & mask_);
        while (entries_[idx].cid != kInvalidCid) {
            if (pool.view(entries_[idx].acc_ref) == mem_acc) return entries_[idx].cid;
            idx = (idx + 1u) & mask_;
        }
        return kInvalidCid;
    }

private:
    struct Entry {
        StringRef acc_ref{};
        uint32_t cid = kInvalidCid;
    };

    void rehash(size_t new_cap, const StringSlabPool& pool) {
        std::vector<Entry> next(new_cap, Entry{});
        const uint64_t next_mask = new_cap - 1u;
        for (const auto& e : entries_) {
            if (e.cid == kInvalidCid) continue;
            const uint64_t h = hash64_str(pool.view(e.acc_ref));
            size_t idx = static_cast<size_t>(h & next_mask);
            while (next[idx].cid != kInvalidCid) idx = (idx + 1u) & next_mask;
            next[idx] = e;
        }
        entries_.swap(next);
        mask_ = next_mask;
    }

    std::vector<Entry> entries_;
    uint64_t mask_ = 0;
    size_t count_ = 0;
};

char ascii_lower(char c) noexcept {
    return (c >= 'A' && c <= 'Z') ? static_cast<char>(c + ('a' - 'A')) : c;
}

bool icontains(std::string_view hay, std::string_view needle) noexcept {
    if (needle.empty()) return true;
    if (hay.size() < needle.size()) return false;
    const char n0 = ascii_lower(needle[0]);
    const size_t lim = hay.size() - needle.size();
    for (size_t i = 0; i <= lim; ++i) {
        if (ascii_lower(hay[i]) != n0) continue;
        bool ok = true;
        for (size_t k = 1; k < needle.size(); ++k) {
            if (ascii_lower(hay[i + k]) != ascii_lower(needle[k])) {
                ok = false;
                break;
            }
        }
        if (ok) return true;
    }
    return false;
}

bool istarts_with(std::string_view s, std::string_view prefix) noexcept {
    if (s.size() < prefix.size()) return false;
    for (size_t i = 0; i < prefix.size(); ++i) {
        if (ascii_lower(s[i]) != ascii_lower(prefix[i])) return false;
    }
    return true;
}

bool looks_like_uniprot_swissprot_acc(std::string_view acc) noexcept {
    const size_t dot = acc.find('.');
    const std::string_view core = (dot == std::string_view::npos) ? acc : acc.substr(0, dot);
    if (core.size() != 6u) return false;
    const auto is_up = [](char c) noexcept { return c >= 'A' && c <= 'Z'; };
    const auto is_dg = [](char c) noexcept { return c >= '0' && c <= '9'; };
    const auto is_an = [&](char c) noexcept { return is_up(c) || is_dg(c); };
    if (!is_up(core[0]) || !is_dg(core[1]) || !is_an(core[2]) ||
        !is_an(core[3]) || !is_an(core[4]) || !is_dg(core[5])) {
        return false;
    }
    if (core[0] == 'O' || core[0] == 'P' || core[0] == 'Q') return true;
    return is_up(core[2]);
}

bool looks_like_pdb_acc(std::string_view acc) noexcept {
    if (istarts_with(acc, "pdb|") || icontains(acc, "|pdb|")) return true;
    if (acc.size() >= 6u && acc[4] == '_' && (acc[0] >= '0' && acc[0] <= '9')) {
        for (size_t k = 1; k < 4u; ++k) {
            const char c = acc[k];
            const bool an = (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
            if (!an) return false;
        }
        for (size_t k = 5; k < acc.size(); ++k) {
            const char c = acc[k];
            const bool an = (c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
            if (!an) return false;
        }
        return true;
    }
    return false;
}

// Recognize a valid secondary accession token immediately following `" >"` in `blastdbcmd -outfmt "%f"`
// exports (e.g. `... [Organism] >XNR99298.1 ...`, `>prf||0907233A ...`, `>193L_A Chain A ...`), while
// never falsely splitting inline prose comparisons such as `"pH >7.5"` or `"mass >50kDa"`.
bool looks_like_blastdbcmd_secondary_acc(std::string_view tok, bool preceded_by_rbracket) noexcept {
    if (tok.size() < 3u || tok.size() > 64u) return false;
    const auto is_alpha = [](char c) noexcept {
        return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
    };
    const auto is_digit = [](char c) noexcept { return c >= '0' && c <= '9'; };
    const auto is_alnum = [&](char c) noexcept { return is_alpha(c) || is_digit(c); };

    if (!is_alnum(tok[0])) return false;

    bool has_pipe = false;
    size_t dot_pos = std::string_view::npos;
    for (size_t i = 0; i < tok.size(); ++i) {
        const char c = tok[i];
        if (c == '|') {
            has_pipe = true;
        } else if (c == '.') {
            if (dot_pos != std::string_view::npos) return false;
            dot_pos = i;
        } else if (!is_alnum(c) && c != '_' && c != ':' && c != '-') {
            return false;
        }
    }

    // Standard `blastdbcmd -outfmt "%f"` multi-deflines place `" >ACC"` immediately after `[Organism]` (`']'`).
    if (preceded_by_rbracket) {
        return true;
    }

    if (has_pipe || looks_like_pdb_acc(tok)) {
        return true;
    }
    if (is_alpha(tok[0]) && dot_pos != std::string_view::npos && dot_pos >= 3u && dot_pos + 1u < tok.size()) {
        bool ver_digits = true;
        for (size_t k = dot_pos + 1u; k < tok.size(); ++k) {
            if (!is_digit(tok[k])) {
                ver_digits = false;
                break;
            }
        }
        if (ver_digits) return true;
    }
    if (is_alpha(tok[0]) && tok.size() >= 6u &&
        (looks_like_uniprot_swissprot_acc(tok) ||
         istarts_with(tok, "NP_") || istarts_with(tok, "YP_") || istarts_with(tok, "AP_") ||
         istarts_with(tok, "XP_") || istarts_with(tok, "WP_") || istarts_with(tok, "ZP_") ||
         istarts_with(tok, "MGYP"))) {
        return true;
    }
    return false;
}

bool find_next_nr_sub_defline_sep(std::string_view hdr,
                                  size_t pos,
                                  size_t& out_sep_pos,
                                  size_t& out_sep_len) noexcept {
    const size_t c1 = hdr.find('\x01', pos);

    size_t search = pos;
    size_t sgt = std::string_view::npos;
    while (search < hdr.size()) {
        const size_t cand = hdr.find(" >", search);
        if (cand == std::string_view::npos || (c1 != std::string_view::npos && cand > c1)) {
            break;
        }
        const size_t tok_beg = cand + 2u;
        if (tok_beg < hdr.size() && static_cast<unsigned char>(hdr[tok_beg]) > 32u) {
            size_t tok_end = tok_beg;
            while (tok_end < hdr.size() &&
                   static_cast<unsigned char>(hdr[tok_end]) > 32u &&
                   hdr[tok_end] != '\x01') {
                ++tok_end;
            }
            const bool after_rbracket = (cand > pos && hdr[cand - 1u] == ']');
            if (looks_like_blastdbcmd_secondary_acc(hdr.substr(tok_beg, tok_end - tok_beg), after_rbracket)) {
                sgt = cand;
                break;
            }
        }
        search = cand + 2u;
    }

    if (c1 != std::string_view::npos && (sgt == std::string_view::npos || c1 < sgt)) {
        out_sep_pos = c1;
        out_sep_len = 1u;
        return true;
    }
    if (sgt != std::string_view::npos) {
        out_sep_pos = sgt;
        out_sep_len = 2u;
        return true;
    }
    return false;
}

bool is_uninformative_hypothetical_title(std::string_view title) noexcept {
    if (title.empty()) return true;
    return icontains(title, "hypothetical") ||
           icontains(title, "uncharacterized") ||
           icontains(title, "unknown") ||
           icontains(title, "unnamed protein") ||
           icontains(title, "predicted protein") ||
           icontains(title, "unassigned") ||
           icontains(title, "no_name");
}

// Split an NCBI `nr` defline (without leading '>' or trailing '\r'/'\n') on either FTP '\x01' (`Ctrl-A`)
// or `blastdbcmd -outfmt "%f"` `" >Accession"` delimiters, invoking
// `fn(uint32_t sub_idx, std::string_view sub_acc, std::string_view sub_title, size_t title_off_in_hdr)`.
template <typename Fn>
uint32_t for_each_nr_sub_defline(std::string_view hdr, Fn&& fn) {
    uint32_t sub_idx = 0;
    size_t pos = 0;
    while (pos <= hdr.size()) {
        size_t sep = std::string_view::npos;
        size_t sep_len = 0u;
        const bool has_sep = find_next_nr_sub_defline_sep(hdr, pos, sep, sep_len);
        const size_t seg_end = has_sep ? sep : hdr.size();

        size_t b = pos;
        while (b < seg_end && static_cast<unsigned char>(hdr[b]) <= 32u) ++b;
        size_t e = seg_end;
        while (e > b && (hdr[e - 1u] == ' ' || hdr[e - 1u] == '\t' || hdr[e - 1u] == '\r')) --e;

        if (b < e) {
            size_t sp = b;
            while (sp < e && static_cast<unsigned char>(hdr[sp]) > 32u) ++sp;
            const std::string_view sub_acc = hdr.substr(b, sp - b);

            size_t tb = sp;
            while (tb < e && static_cast<unsigned char>(hdr[tb]) <= 32u) ++tb;
            const std::string_view sub_title = (tb < e) ? hdr.substr(tb, e - tb) : std::string_view{};
            const size_t title_off = (tb < e) ? tb : e;
            fn(sub_idx, sub_acc, sub_title, title_off);
            ++sub_idx;
        }

        if (!has_sep) break;
        pos = sep + sep_len;
    }
    return sub_idx;
}

std::vector<std::filesystem::path> resolve_cluster_tsv_files(const std::filesystem::path& clusters_path) {
    namespace fs = std::filesystem;
    if (!fs::exists(clusters_path)) {
        throw std::runtime_error("Cluster TSV path does not exist: " + clusters_path.string());
    }
    if (!fs::is_directory(clusters_path)) {
        return {clusters_path};
    }
    const fs::path mf = clusters_path / "manifest.txt";
    if (!fs::exists(mf)) {
        throw std::runtime_error("Sharded cluster directory missing manifest.txt: " + clusters_path.string());
    }
    std::ifstream ifs(mf);
    std::string line;
    std::vector<std::pair<int, fs::path>> parts;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::string tag;
        iss >> tag;
        if (tag == "part") {
            int idx = 0;
            uint64_t recs = 0, pbytes = 0;
            std::string rel;
            iss >> idx >> recs >> pbytes >> rel;
            (void)recs;
            (void)pbytes;
            parts.emplace_back(idx, clusters_path / rel);
        }
    }
    std::sort(parts.begin(), parts.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    if (parts.empty()) {
        throw std::runtime_error("No shard parts listed in: " + mf.string());
    }
    std::vector<fs::path> out;
    out.reserve(parts.size());
    for (const auto& [idx, p] : parts) {
        (void)idx;
        if (!fs::exists(p)) {
            throw std::runtime_error("Missing sharded TSV part file: " + p.string());
        }
        out.push_back(p);
    }
    return out;
}

template <typename LineFn>
void stream_text_or_gz_lines(const std::filesystem::path& file_path, LineFn&& on_line) {
    constexpr size_t kChunk = 32ULL << 20;
    std::vector<char> buf(kChunk);
    std::string carry;

    if (has_gzip_ext(file_path)) {
        gzFile gz = gzopen(file_path.c_str(), "rb");
        if (!gz) {
            throw std::runtime_error("Failed to open gzip file: " + file_path.string());
        }
        gzbuffer(gz, 1u << 20);
        while (true) {
            const int rd = gzread(gz, buf.data(), static_cast<unsigned>(buf.size()));
            if (rd < 0) {
                gzclose(gz);
                throw std::runtime_error("gzread error in: " + file_path.string());
            }
            if (rd == 0) break;
            carry.append(buf.data(), static_cast<size_t>(rd));
            size_t pos = 0;
            while (true) {
                const size_t nl = carry.find('\n', pos);
                if (nl == std::string::npos) break;
                std::string_view sv(carry.data() + pos, nl - pos);
                if (!sv.empty() && sv.back() == '\r') sv.remove_suffix(1);
                if (!sv.empty()) on_line(sv);
                pos = nl + 1u;
            }
            carry.erase(0, pos);
        }
        if (gzclose(gz) != Z_OK) {
            throw std::runtime_error("Corrupt gzip trailer in: " + file_path.string());
        }
    } else {
        const int fd = ::open(file_path.c_str(), O_RDONLY);
        if (fd < 0) {
            throw std::runtime_error("Failed to open file: " + file_path.string());
        }
        while (true) {
            const ssize_t rd = ::read(fd, buf.data(), buf.size());
            if (rd < 0) {
                if (errno == EINTR) continue;
                ::close(fd);
                throw std::runtime_error("read error on: " + file_path.string());
            }
            if (rd == 0) break;
            carry.append(buf.data(), static_cast<size_t>(rd));
            size_t pos = 0;
            while (true) {
                const size_t nl = carry.find('\n', pos);
                if (nl == std::string::npos) break;
                std::string_view sv(carry.data() + pos, nl - pos);
                if (!sv.empty() && sv.back() == '\r') sv.remove_suffix(1);
                if (!sv.empty()) on_line(sv);
                pos = nl + 1u;
            }
            carry.erase(0, pos);
        }
        ::close(fd);
    }

    if (!carry.empty()) {
        std::string_view sv(carry);
        if (!sv.empty() && sv.back() == '\r') sv.remove_suffix(1);
        if (!sv.empty()) on_line(sv);
    }
}

std::vector<std::string> peek_first_fasta_accessions(const std::filesystem::path& fasta_path, size_t max_count) {
    std::vector<std::string> out;
    out.reserve(max_count);
    constexpr size_t kPeekChunk = 2ULL << 20;
    std::vector<char> buf(kPeekChunk);
    std::string carry;

    auto drain_lines = [&](bool is_eof) {
        size_t pos = 0;
        while (out.size() < max_count) {
            const size_t nl = carry.find('\n', pos);
            if (nl == std::string::npos) {
                if (is_eof && pos < carry.size() && carry[pos] == '>') {
                    std::string_view hdr(carry.data() + pos + 1u, carry.size() - pos - 1u);
                    if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);
                    size_t b = 0;
                    while (b < hdr.size() && static_cast<unsigned char>(hdr[b]) <= 32u) ++b;
                    size_t sp = b;
                    while (sp < hdr.size() && static_cast<unsigned char>(hdr[sp]) > 32u) ++sp;
                    if (b < sp) out.emplace_back(hdr.substr(b, sp - b));
                    pos = carry.size();
                }
                break;
            }
            if (nl > pos && carry[pos] == '>') {
                std::string_view hdr(carry.data() + pos + 1u, nl - pos - 1u);
                if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);
                size_t b = 0;
                while (b < hdr.size() && static_cast<unsigned char>(hdr[b]) <= 32u) ++b;
                size_t sp = b;
                while (sp < hdr.size() && static_cast<unsigned char>(hdr[sp]) > 32u) ++sp;
                if (b < sp) out.emplace_back(hdr.substr(b, sp - b));
            }
            pos = nl + 1u;
        }
        carry.erase(0, pos);
    };

    if (has_gzip_ext(fasta_path)) {
        gzFile gz = gzopen(fasta_path.c_str(), "rb");
        if (!gz) throw std::runtime_error("Failed to open FASTA.gz: " + fasta_path.string());
        while (out.size() < max_count) {
            const int rd = gzread(gz, buf.data(), static_cast<unsigned>(buf.size()));
            if (rd <= 0) break;
            carry.append(buf.data(), static_cast<size_t>(rd));
            drain_lines(false);
        }
        drain_lines(true);
        gzclose(gz);
    } else {
        const int fd = ::open(fasta_path.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("Failed to open FASTA: " + fasta_path.string());
        while (out.size() < max_count) {
            const ssize_t rd = ::read(fd, buf.data(), buf.size());
            if (rd < 0) {
                if (errno == EINTR) continue;
                break;
            }
            if (rd == 0) break;
            carry.append(buf.data(), static_cast<size_t>(rd));
            drain_lines(false);
        }
        drain_lines(true);
        ::close(fd);
    }
    return out;
}

struct FastaWaveRec {
    uint64_t rec_idx = 0;
    uint64_t hdr_abs_file_off = UINT64_MAX;  // byte offset of first char after '>' in uncompressed file
    std::string_view hdr;                    // defline without '>' or trailing '\r'/'\n'
    std::string_view seq_body;               // raw multi-line sequence body
};

// Stream FASTA/FASTA.gz in 128 MiB record-aligned waves, parsing record boundaries in parallel across `nthreads`
// and invoking `on_wave(const std::vector<FastaWaveRec>& recs)` while the wave buffer is live in RAM.
template <typename WaveFn>
uint64_t stream_fasta_record_waves(const std::filesystem::path& fasta_path,
                                   int nthreads,
                                   WaveFn&& on_wave) {
    constexpr size_t kWinBytes = 128ULL << 20;
    const bool is_gz = has_gzip_ext(fasta_path);
    std::vector<char> rbuf(is_gz ? (16ULL << 20) : kWinBytes);
    std::string carry;
    uint64_t carry_abs_off = 0;
    uint64_t next_rec_idx = 0;

    int fd = -1;
    uint64_t file_size = 0;
    uint64_t cur_off = 0;
    gzFile gz = nullptr;

    if (is_gz) {
        gz = gzopen(fasta_path.c_str(), "rb");
        if (!gz) throw std::runtime_error("Failed to open gzip FASTA: " + fasta_path.string());
        gzbuffer(gz, 1u << 20);
    } else {
        struct stat st{};
        if (::stat(fasta_path.c_str(), &st) != 0) {
            throw std::runtime_error("stat failed on FASTA: " + fasta_path.string());
        }
        file_size = static_cast<uint64_t>(st.st_size);
        fd = ::open(fasta_path.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("open failed on FASTA: " + fasta_path.string());
    }

    std::vector<std::vector<FastaWaveRec>> th_recs(static_cast<size_t>(nthreads));
    std::vector<FastaWaveRec> wave_recs;

    while (true) {
        bool is_eof = false;
        if (is_gz) {
            const size_t target_carry = std::max<size_t>(kWinBytes, carry.size() + (16ULL << 20));
            while (carry.size() < target_carry) {
                const int rd = gzread(gz, rbuf.data(), static_cast<unsigned>(rbuf.size()));
                if (rd < 0) {
                    gzclose(gz);
                    throw std::runtime_error("gzread error on FASTA.gz: " + fasta_path.string());
                }
                if (rd == 0) {
                    is_eof = true;
                    break;
                }
                carry.append(rbuf.data(), static_cast<size_t>(rd));
            }
        } else {
            if (cur_off < file_size) {
                const size_t rd = static_cast<size_t>(std::min<uint64_t>(rbuf.size(), file_size - cur_off));
                pread_exact_fd(fd, rbuf.data(), rd, cur_off, fasta_path.string());
                cur_off += rd;
                carry.append(rbuf.data(), rd);
            }
            if (cur_off >= file_size) is_eof = true;
        }

        if (carry.empty() && is_eof) break;

        size_t valid_end = is_eof ? carry.size() : 0u;
        if (!is_eof && carry.size() >= 2u) {
            for (size_t k = carry.size(); k >= 2u; --k) {
                if (carry[k - 1u] == '>' && carry[k - 2u] == '\n') {
                    valid_end = k - 1u;
                    break;
                }
            }
        }
        if (valid_end == 0u) continue;

        const int eff_t = (valid_end >= 262144u && nthreads > 1) ? nthreads : 1;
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
            auto& loc = th_recs[static_cast<size_t>(t)];
            loc.clear();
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

                std::string_view body{};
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
                    body = std::string_view(carry.data() + nl + 1u, next_rec - (nl + 1u));
                }
                const uint64_t hdr_off = is_gz ? UINT64_MAX : (carry_abs_off + pos + 1ULL);
                loc.push_back(FastaWaveRec{0ULL, hdr_off, hdr, body});
                pos = next_rec;
            }
        }

        size_t tot_w = 0;
        for (int t = 0; t < eff_t; ++t) tot_w += th_recs[static_cast<size_t>(t)].size();
        wave_recs.clear();
        wave_recs.reserve(tot_w);
        for (int t = 0; t < eff_t; ++t) {
            for (auto& r : th_recs[static_cast<size_t>(t)]) {
                r.rec_idx = next_rec_idx++;
                wave_recs.push_back(r);
            }
        }

        if (!wave_recs.empty()) {
            on_wave(wave_recs);
        }

        carry.erase(0, valid_end);
        carry_abs_off += valid_end;
        if (is_eof && carry.empty()) break;
    }

    if (is_gz && gz != nullptr) {
        if (gzclose(gz) != Z_OK) {
            throw std::runtime_error("Corrupt gzip trailer in FASTA.gz: " + fasta_path.string());
        }
    } else if (fd >= 0) {
        ::close(fd);
    }

    return next_rec_idx;
}

bool parse_tsv_pair(std::string_view line,
                    bool mmseqs_order,
                    std::string_view& out_mem,
                    std::string_view& out_rep) noexcept {
    size_t sep = 0;
    while (sep < line.size() && line[sep] != '\t' && line[sep] != ' ') ++sep;
    if (sep == 0 || sep >= line.size()) return false;
    const std::string_view c1 = line.substr(0, sep);
    size_t c2_beg = sep + 1u;
    while (c2_beg < line.size() && (line[c2_beg] == '\t' || line[c2_beg] == ' ')) ++c2_beg;
    if (c2_beg >= line.size()) return false;
    size_t c2_end = c2_beg;
    while (c2_end < line.size() && line[c2_end] != '\t' && line[c2_end] != ' ' && line[c2_end] != '\r') {
        ++c2_end;
    }
    const std::string_view c2 = line.substr(c2_beg, c2_end - c2_beg);
    if (c2.empty()) return false;
    if (mmseqs_order) {
        out_rep = c1;
        out_mem = c2;
    } else {
        out_mem = c1;
        out_rep = c2;
    }
    return true;
}

void append_wrapped_clean_sequence(std::string& dst,
                                   std::string_view raw_body,
                                   uint32_t line_width,
                                   uint32_t& out_residue_len) {
    out_residue_len = 0;
    if (line_width == 0u) {
        for (char ch : raw_body) {
            if (static_cast<unsigned char>(ch) > 32u) {
                dst.push_back(ch);
                ++out_residue_len;
            }
        }
        dst.push_back('\n');
        return;
    }
    uint32_t col = 0;
    for (char ch : raw_body) {
        if (static_cast<unsigned char>(ch) <= 32u) continue;
        dst.push_back(ch);
        ++out_residue_len;
        if (++col == line_width) {
            dst.push_back('\n');
            col = 0;
        }
    }
    if (col != 0u || out_residue_len == 0u) {
        dst.push_back('\n');
    }
}

}  // namespace

int32_t score_ncbi_clustered_nr_defline(std::string_view accession, std::string_view title) noexcept {
    int32_t score = 0;

    // 1. Database Source / Accession Curation Hierarchy (NCBI ClusteredNR NAR specification)
    const bool is_curated_refseq =
        istarts_with(accession, "NP_") || istarts_with(accession, "YP_") || istarts_with(accession, "AP_") ||
        icontains(accession, "|NP_") || icontains(accession, "|YP_") || icontains(accession, "|AP_");
    const bool is_model_refseq =
        istarts_with(accession, "XP_") || istarts_with(accession, "ZP_") ||
        icontains(accession, "|XP_") || icontains(accession, "|ZP_");
    const bool is_pgap_wp =
        istarts_with(accession, "WP_") || icontains(accession, "|WP_");
    const bool is_swissprot =
        istarts_with(accession, "sp|") || icontains(accession, "|sp|") ||
        istarts_with(title, "RecName:") ||
        (looks_like_uniprot_swissprot_acc(accession) && !is_curated_refseq && !is_model_refseq && !is_pgap_wp);
    const bool is_pdb = looks_like_pdb_acc(accession);

    if (is_curated_refseq || is_swissprot) {
        score += 5000;
    } else if (is_model_refseq) {
        score += 3800;
    } else if (is_pgap_wp) {
        score += 3200;
    } else if (is_pdb) {
        score += 2200;
    } else if (istarts_with(accession, "MAG:") || istarts_with(accession, "TPA:") ||
               istarts_with(accession, "MGYP")) {
        score += 700;
    } else {
        score += 1500;  // Standard INSDC (GenBank / EMBL / DDBJ)
    }

    if (title.empty()) {
        return score - 10000;
    }

    // 2. Functional Annotation Quality & Uninformative Title Penalties
    if (is_uninformative_hypothetical_title(title)) {
        score -= 6000;
    }
    if (icontains(title, "low quality protein") || icontains(title, "frameshift") ||
        icontains(title, "pseudogene")) {
        score -= 2800;
    }
    if (icontains(title, "partial") || icontains(title, "fragment")) {
        score -= 2200;
    }
    if (icontains(title, "synthetic construct") || icontains(title, "artificial sequence") ||
        icontains(title, "cloning vector")) {
        score -= 2000;
    }
    if (istarts_with(title, "Chain ") || icontains(title, "crystal structure") ||
        icontains(title, "solution structure") || icontains(title, "cryo-em")) {
        score -= 700;
    }
    if (icontains(title, "duf") || icontains(title, "upf0") ||
        icontains(title, "domain-containing protein")) {
        score -= 900;
    } else if (icontains(title, "family protein")) {
        score -= 350;
    }
    if (icontains(title, "putative") || icontains(title, "probable") || icontains(title, "possible")) {
        score -= 300;
    }
    if (istarts_with(title, "MULTISPECIES:")) {
        score -= 150;
    }

    // Extract functional core length prior to trailing `[Organism]`
    const size_t lbr = title.rfind('[');
    const size_t rbr = (lbr != std::string_view::npos) ? title.find(']', lbr + 1u) : std::string_view::npos;
    const std::string_view func_part =
        (lbr != std::string_view::npos && rbr != std::string_view::npos) ? title.substr(0, lbr) : title;
    if (func_part.size() >= 10u && func_part.size() <= 140u) {
        score += 300;
    } else if (func_part.size() <= 3u) {
        score -= 800;
    }

    // 3. Taxonomy & Major Model Organism Prioritization (NCBI ClusteredNR specification)
    if (lbr != std::string_view::npos && rbr != std::string_view::npos && rbr > lbr + 2u) {
        const std::string_view org = title.substr(lbr + 1u, rbr - lbr - 1u);
        score += 250;
        if (icontains(org, "Homo sapiens") || icontains(org, "Mus musculus") ||
            icontains(org, "Rattus norvegicus") || icontains(org, "Danio rerio") ||
            icontains(org, "Drosophila melanogaster") || icontains(org, "Caenorhabditis elegans") ||
            icontains(org, "Saccharomyces cerevisiae") || icontains(org, "Schizosaccharomyces pombe") ||
            icontains(org, "Arabidopsis thaliana") || icontains(org, "Escherichia coli") ||
            icontains(org, "Bacillus subtilis") || icontains(org, "Mycobacterium tuberculosis") ||
            icontains(org, "Pseudomonas aeruginosa") || icontains(org, "Zea mays") ||
            icontains(org, "Oryza sativa")) {
            score += 700;
        }
        if (icontains(org, "uncultured") || icontains(org, "environmental") ||
            icontains(org, "metagenome") || icontains(org, "unclassified") ||
            icontains(org, "unidentified") || org == "bacterium" || org == "archaea" ||
            org == "Bacteria") {
            score -= 500;
        }
    }

    return score;
}

ClusteredNrStats build_clustered_nr(const ClusteredNrOptions& opts) {
    const auto t_all0 = std::chrono::steady_clock::now();
    if (opts.input_fasta.empty() || !std::filesystem::exists(opts.input_fasta)) {
        throw std::runtime_error("Input FASTA does not exist: " + opts.input_fasta.string());
    }
    if (opts.out_fasta.empty()) {
        throw std::runtime_error("Output FASTA path (--out-fasta / -o) is required");
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.threads));
    const auto tsv_files = resolve_cluster_tsv_files(opts.clusters_path);
    const bool fasta_is_gz = has_gzip_ext(opts.input_fasta);

    ClusteredNrStats stats{};
    StringSlabPool str_pool;
    AccessionIdMap rep_id_map(1ULL << 16);

    // ---- Step 1: Load Cluster Topology (`rec_to_cid` + `rep_rec_idx`) ----
    const auto t_tsv0 = std::chrono::steady_clock::now();
    std::vector<uint32_t> rec_to_cid;
    std::vector<uint16_t> rec_mem_fp16;
    std::vector<uint64_t> rep_rec_idx;
    std::vector<std::string> first_tsv_members;
    first_tsv_members.reserve(64);

    for (const auto& tf : tsv_files) {
        stream_text_or_gz_lines(tf, [&](std::string_view line) {
            std::string_view mem_acc, rep_acc;
            if (!parse_tsv_pair(line, opts.mmseqs_tsv, mem_acc, rep_acc)) return;
            bool inserted = false;
            const uint32_t cid = rep_id_map.get_or_insert(rep_acc, str_pool, inserted);
            if (inserted) {
                rep_rec_idx.push_back(kInvalidRecIdx);
            }
            const uint64_t row_idx = rec_to_cid.size();
            if (first_tsv_members.size() < 64u) {
                first_tsv_members.emplace_back(mem_acc);
            }
            rec_to_cid.push_back(cid);
            rec_mem_fp16.push_back(fp16_str(mem_acc));
            if (mem_acc == rep_acc && rep_rec_idx[cid] == kInvalidRecIdx) {
                rep_rec_idx[cid] = row_idx;
            }
        });
    }

    const uint32_t num_clusters = static_cast<uint32_t>(rep_id_map.size());
    stats.total_clusters = num_clusters;
    if (num_clusters == 0u || rec_to_cid.empty()) {
        throw std::runtime_error("Cluster TSV contained 0 valid <member, rep> rows: " + opts.clusters_path.string());
    }

    // Peek first <= 64 FASTA headers (`< 0.5 ms`) to verify 1:1 row alignment with `yclust` TSV;
    // automatically switch to unordered hash lookup if an external out-of-order TSV (e.g. MMseqs2) was supplied!
    const auto first_fa_accs = peek_first_fasta_accessions(opts.input_fasta, 64u);
    bool ordered_fast_path = (first_fa_accs.size() == first_tsv_members.size());
    if (ordered_fast_path) {
        for (size_t i = 0; i < first_fa_accs.size(); ++i) {
            if (first_fa_accs[i] != first_tsv_members[i]) {
                ordered_fast_path = false;
                break;
            }
        }
    }

    UnorderedMemberMap unordered_map;
    if (!ordered_fast_path) {
        const size_t n_rows = rec_to_cid.size();
        std::vector<uint32_t>().swap(rec_to_cid);
        std::vector<uint16_t>().swap(rec_mem_fp16);
        std::fill(rep_rec_idx.begin(), rep_rec_idx.end(), kInvalidRecIdx);
        unordered_map.reserve(n_rows);
        for (const auto& tf : tsv_files) {
            stream_text_or_gz_lines(tf, [&](std::string_view line) {
                std::string_view mem_acc, rep_acc;
                if (!parse_tsv_pair(line, opts.mmseqs_tsv, mem_acc, rep_acc)) return;
                const uint32_t cid = rep_id_map.find(rep_acc, str_pool);
                if (cid != kInvalidCid) {
                    unordered_map.insert(mem_acc, cid, str_pool);
                }
            });
        }
    }
    stats.used_ordered_fast_path = ordered_fast_path;
    stats.load_tsv_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_tsv0).count();

    // ---- Step 2: Pass 1 — Parallel Defline Quality Scoring & Same-Sequence `\x01` Rep-ID Promotion ----
    const auto t_p10 = std::chrono::steady_clock::now();
    std::vector<StringRef> final_rep_acc_ref(num_clusters);
    for (uint32_t c = 0; c < num_clusters; ++c) {
        final_rep_acc_ref[c] = rep_id_map.ref_of(c);
    }

    std::vector<uint32_t> cluster_seq_cnt(num_clusters, 0u);
    std::vector<uint32_t> cluster_acc_cnt(num_clusters, 0u);
    std::vector<int32_t>  best_score(num_clusters, kUnsetScore);
    std::vector<uint8_t>  best_is_rep(num_clusters, 0u);
    std::vector<uint64_t> best_rec(num_clusters, kInvalidRecIdx);
    std::vector<uint32_t> best_sub(num_clusters, 0u);
    std::vector<uint8_t>  best_informative(num_clusters, 0u);
    std::vector<uint8_t>  rep_sub0_informative(num_clusters, 0u);
    std::vector<uint64_t> best_title_abs_off(fasta_is_gz ? 0u : num_clusters, 0ULL);
    std::vector<uint32_t> best_title_len(fasta_is_gz ? 0u : num_clusters, 0u);
    std::vector<StringRef> borrowed_title_ref(num_clusters, StringRef{0u, 0u, 0u});
    std::vector<StringRef> title_src_acc_ref(num_clusters, StringRef{0u, 0u, 0u});

    struct Pass1RecEval {
        uint32_t cid = kInvalidCid;
        uint32_t sub_count = 0;
        int32_t best_sc = kUnsetScore;
        uint32_t best_sub_idx = 0;
        uint64_t best_t_off = 0;
        uint32_t best_t_len = 0;
        std::string_view best_acc_sv{};
        std::string_view best_title_sv{};
        bool is_rep_rec = false;
        bool sub0_informative = false;
        bool best_informative = false;
        bool promote_rep_acc = false;
    };
    std::vector<Pass1RecEval> wave_evals;

    const uint64_t total_fa_recs = stream_fasta_record_waves(
        opts.input_fasta, nthreads, [&](const std::vector<FastaWaveRec>& wrecs) {
            const size_t wn = wrecs.size();
            wave_evals.assign(wn, Pass1RecEval{});

            #pragma omp parallel for schedule(static) num_threads(nthreads) if(wn >= 512u && nthreads > 1)
            for (size_t i = 0; i < wn; ++i) {
                const auto& wr = wrecs[i];
                Pass1RecEval ev{};

                std::string_view sub0_acc{};
                int32_t sub0_sc = kUnsetScore;
                bool matched_raw_rep = false;
                uint32_t resolved_cid = kInvalidCid;

                ev.sub_count = for_each_nr_sub_defline(
                    wr.hdr, [&](uint32_t sub_idx, std::string_view sacc, std::string_view stitle, size_t toff) {
                        if (sub_idx == 0u) {
                            sub0_acc = sacc;
                            ev.sub0_informative = !is_uninformative_hypothetical_title(stitle);
                            if (ordered_fast_path) {
                                if (wr.rec_idx < rec_to_cid.size() &&
                                    fp16_str(sacc) == rec_mem_fp16[static_cast<size_t>(wr.rec_idx)]) {
                                    resolved_cid = rec_to_cid[static_cast<size_t>(wr.rec_idx)];
                                }
                            } else {
                                resolved_cid = unordered_map.find(sacc, str_pool);
                            }
                        } else if (!ordered_fast_path && resolved_cid == kInvalidCid) {
                            resolved_cid = unordered_map.find(sacc, str_pool);
                        }

                        if (resolved_cid != kInvalidCid &&
                            sacc == str_pool.view(rep_id_map.ref_of(resolved_cid))) {
                            matched_raw_rep = true;
                        }

                        const int32_t sc = score_ncbi_clustered_nr_defline(sacc, stitle);
                        if (sub_idx == 0u) sub0_sc = sc;
                        if (sc > ev.best_sc) {
                            ev.best_sc = sc;
                            ev.best_sub_idx = sub_idx;
                            ev.best_acc_sv = sacc;
                            ev.best_title_sv = stitle;
                            ev.best_informative = !is_uninformative_hypothetical_title(stitle);
                            if (!fasta_is_gz) {
                                ev.best_t_off = wr.hdr_abs_file_off + toff;
                                ev.best_t_len = static_cast<uint32_t>(stitle.size());
                            }
                        }
                    });

                if (resolved_cid == kInvalidCid) {
                    continue;
                }
                ev.cid = resolved_cid;
                ev.is_rep_rec = ordered_fast_path
                                    ? (rep_rec_idx[resolved_cid] == wr.rec_idx ||
                                       (rep_rec_idx[resolved_cid] == kInvalidRecIdx && matched_raw_rep))
                                    : matched_raw_rep;
                if (ev.is_rep_rec && !opts.keep_raw_rep_id && ev.best_sub_idx > 0u && ev.best_sc > sub0_sc) {
                    ev.promote_rep_acc = true;
                }
                (void)sub0_acc;
                wave_evals[i] = ev;
            }

            // Deterministic sequential reduction in ascending `rec_idx` order!
            for (size_t i = 0; i < wn; ++i) {
                const auto& wr = wrecs[i];
                const auto& ev = wave_evals[i];
                if (ev.cid == kInvalidCid) {
                    throw std::runtime_error(
                        "FASTA record #" + std::to_string(wr.rec_idx) +
                        " could not be matched to any cluster assignment in " + opts.clusters_path.string());
                }
                const uint32_t cid = ev.cid;
                cluster_seq_cnt[cid] += 1u;
                cluster_acc_cnt[cid] += std::max<uint32_t>(1u, ev.sub_count);
                stats.total_expanded_accessions += std::max<uint32_t>(1u, ev.sub_count);

                bool is_rep = ev.is_rep_rec;
                if (is_rep && rep_rec_idx[cid] == kInvalidRecIdx) {
                    rep_rec_idx[cid] = wr.rec_idx;
                } else if (rep_rec_idx[cid] != wr.rec_idx) {
                    is_rep = false;
                }

                if (is_rep) {
                    rep_sub0_informative[cid] = ev.sub0_informative ? 1u : 0u;
                    if (ev.promote_rep_acc && !ev.best_acc_sv.empty()) {
                        final_rep_acc_ref[cid] = str_pool.intern_copy(ev.best_acc_sv);
                        ++stats.promoted_same_seq_rep_ids;
                    }
                }

                const uint8_t rep_flag = is_rep ? 1u : 0u;
                const bool take =
                    (best_rec[cid] == kInvalidRecIdx) ||
                    (ev.best_sc != best_score[cid]
                         ? (ev.best_sc > best_score[cid])
                         : (rep_flag != best_is_rep[cid]
                                ? (rep_flag > best_is_rep[cid])
                                : (wr.rec_idx != best_rec[cid]
                                       ? (wr.rec_idx < best_rec[cid])
                                       : (ev.best_sub_idx < best_sub[cid]))));
                if (take) {
                    best_score[cid] = ev.best_sc;
                    best_is_rep[cid] = rep_flag;
                    best_rec[cid] = wr.rec_idx;
                    best_sub[cid] = ev.best_sub_idx;
                    best_informative[cid] = ev.best_informative ? 1u : 0u;
                    if (!opts.out_summary_tsv.empty() && !ev.best_acc_sv.empty()) {
                        title_src_acc_ref[cid] = str_pool.intern_copy(ev.best_acc_sv);
                    }
                    if (fasta_is_gz) {
                        borrowed_title_ref[cid] = str_pool.intern_copy(ev.best_title_sv);
                    } else {
                        best_title_abs_off[cid] = ev.best_t_off;
                        best_title_len[cid] = ev.best_t_len;
                    }
                }
            }
        });

    stats.total_fasta_records = total_fa_recs;
    std::vector<uint16_t>().swap(rec_mem_fp16);

    // Fallback for any custom TSV missing a self-row (`mem_acc == rep_acc`): anchor to `best_rec[cid]`
    for (uint32_t c = 0; c < num_clusters; ++c) {
        if (rep_rec_idx[c] == kInvalidRecIdx && best_rec[c] != kInvalidRecIdx) {
            rep_rec_idx[c] = best_rec[c];
        }
        if (best_informative[c]) {
            ++stats.non_hypothetical_clusters;
        }
        if (best_rec[c] != rep_rec_idx[c] || best_sub[c] > 0u) {
            ++stats.upgraded_homolog_titles;
        }
    }

    // Materialize ONLY borrowed titles (`best_rec[cid] != rep_rec_idx[cid]`) on uncompressed FASTA via sorted `pread`!
    if (!fasta_is_gz) {
        struct BorrowReq {
            uint64_t off;
            uint32_t len;
            uint32_t cid;
        };
        std::vector<BorrowReq> breqs;
        for (uint32_t c = 0; c < num_clusters; ++c) {
            if (best_rec[c] != kInvalidRecIdx && best_rec[c] != rep_rec_idx[c] && best_title_len[c] > 0u) {
                breqs.push_back(BorrowReq{best_title_abs_off[c], best_title_len[c], c});
            }
        }
        std::vector<uint64_t>().swap(best_title_abs_off);
        std::vector<uint32_t>().swap(best_title_len);

        if (!breqs.empty()) {
            std::sort(breqs.begin(), breqs.end(),
                      [](const BorrowReq& a, const BorrowReq& b) noexcept { return a.off < b.off; });
            const int fd = ::open(opts.input_fasta.c_str(), O_RDONLY);
            if (fd < 0) {
                throw std::runtime_error("Failed reopening FASTA for borrowed titles: " + opts.input_fasta.string());
            }
            std::string tbuf;
            for (const auto& br : breqs) {
                tbuf.resize(br.len);
                pread_exact_fd(fd, tbuf.data(), br.len, br.off, opts.input_fasta.string());
                borrowed_title_ref[br.cid] = str_pool.intern_copy(tbuf);
            }
            ::close(fd);
        }
    }
    stats.pass1_score_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_p10).count();

    // ---- Step 3: Pass 2 — Parallel Wave Export of `nr_cluster_seq.fa` & `\x01`-Expanded Membership TSV ----
    const auto t_p20 = std::chrono::steady_clock::now();
    if (!opts.out_fasta.parent_path().empty()) {
        std::filesystem::create_directories(opts.out_fasta.parent_path());
    }
    FILE* fp_fa = std::fopen(opts.out_fasta.c_str(), "wb");
    if (!fp_fa) {
        throw std::runtime_error("Failed to create output FASTA: " + opts.out_fasta.string());
    }
    std::vector<char> fa_iobuf(8ULL << 20);
    std::setvbuf(fp_fa, fa_iobuf.data(), _IOFBF, fa_iobuf.size());

    FILE* fp_mem = nullptr;
    std::vector<char> mem_iobuf;
    if (!opts.out_members_tsv.empty()) {
        if (!opts.out_members_tsv.parent_path().empty()) {
            std::filesystem::create_directories(opts.out_members_tsv.parent_path());
        }
        fp_mem = std::fopen(opts.out_members_tsv.c_str(), "wb");
        if (!fp_mem) {
            std::fclose(fp_fa);
            throw std::runtime_error("Failed to create output members TSV: " + opts.out_members_tsv.string());
        }
        mem_iobuf.resize(8ULL << 20);
        std::setvbuf(fp_mem, mem_iobuf.data(), _IOFBF, mem_iobuf.size());
    }

    FILE* fp_sum = nullptr;
    std::vector<char> sum_iobuf;
    if (!opts.out_summary_tsv.empty()) {
        if (!opts.out_summary_tsv.parent_path().empty()) {
            std::filesystem::create_directories(opts.out_summary_tsv.parent_path());
        }
        fp_sum = std::fopen(opts.out_summary_tsv.c_str(), "wb");
        if (!fp_sum) {
            if (fp_mem) std::fclose(fp_mem);
            std::fclose(fp_fa);
            throw std::runtime_error("Failed to create output summary TSV: " + opts.out_summary_tsv.string());
        }
        sum_iobuf.resize(4ULL << 20);
        std::setvbuf(fp_sum, sum_iobuf.data(), _IOFBF, sum_iobuf.size());
        constexpr const char* kSumHdr =
            "rep_accession\tcluster_records\texpanded_accessions\trep_length\ttitle_source_accession\tcluster_title\n";
        fwrite_exact_fp(fp_sum, kSumHdr, std::strlen(kSumHdr), opts.out_summary_tsv.string());
    }

    std::vector<std::string> th_fa_bufs(static_cast<size_t>(nthreads));
    std::vector<std::string> th_mem_bufs(static_cast<size_t>(nthreads));
    std::vector<std::string> th_sum_bufs(static_cast<size_t>(nthreads));

    (void)stream_fasta_record_waves(
        opts.input_fasta, nthreads, [&](const std::vector<FastaWaveRec>& wrecs) {
            const size_t wn = wrecs.size();
            const int eff_t = (wn >= 256u && nthreads > 1) ? nthreads : 1;

            #pragma omp parallel num_threads(eff_t)
            {
                const int tid = omp_get_thread_num();
                std::string& fa_b = th_fa_bufs[static_cast<size_t>(tid)];
                std::string& mem_b = th_mem_bufs[static_cast<size_t>(tid)];
                std::string& sum_b = th_sum_bufs[static_cast<size_t>(tid)];
                fa_b.clear();
                mem_b.clear();
                sum_b.clear();

                const size_t beg = (wn * static_cast<size_t>(tid)) / static_cast<size_t>(eff_t);
                const size_t end = (wn * static_cast<size_t>(tid + 1)) / static_cast<size_t>(eff_t);

                for (size_t i = beg; i < end; ++i) {
                    const auto& wr = wrecs[i];
                    uint32_t cid = kInvalidCid;
                    if (ordered_fast_path) {
                        cid = rec_to_cid[static_cast<size_t>(wr.rec_idx)];
                    } else {
                        for_each_nr_sub_defline(
                            wr.hdr, [&](uint32_t sub_idx, std::string_view sacc, std::string_view, size_t) {
                                (void)sub_idx;
                                if (cid == kInvalidCid) cid = unordered_map.find(sacc, str_pool);
                            });
                    }
                    const std::string_view rep_acc = str_pool.view(final_rep_acc_ref[cid]);

                    std::string_view inline_win_title{};
                    std::string_view inline_win_acc{};
                    const bool win_on_this_rec = (!fasta_is_gz && best_rec[cid] == wr.rec_idx);

                    if (fp_mem != nullptr || win_on_this_rec) {
                        const uint32_t n_subs = for_each_nr_sub_defline(
                            wr.hdr, [&](uint32_t sub_idx, std::string_view sacc, std::string_view stitle, size_t) {
                                if (win_on_this_rec && sub_idx == best_sub[cid]) {
                                    inline_win_title = stitle;
                                    inline_win_acc = sacc;
                                }
                                if (fp_mem != nullptr) {
                                    if (opts.mmseqs_tsv) {
                                        mem_b.append(rep_acc);
                                        mem_b.push_back('\t');
                                        mem_b.append(sacc);
                                    } else {
                                        mem_b.append(sacc);
                                        mem_b.push_back('\t');
                                        mem_b.append(rep_acc);
                                    }
                                    if (opts.members_with_title) {
                                        mem_b.push_back('\t');
                                        mem_b.append(stitle);
                                    }
                                    mem_b.push_back('\n');
                                }
                            });
                        (void)n_subs;
                    }

                    if (rep_rec_idx[cid] == wr.rec_idx) {
                        const std::string_view win_title =
                            win_on_this_rec ? inline_win_title : str_pool.view(borrowed_title_ref[cid]);

                        fa_b.push_back('>');
                        fa_b.append(rep_acc);
                        if (!win_title.empty()) {
                            fa_b.push_back(' ');
                            fa_b.append(win_title);
                        }
                        if (opts.append_cluster_size) {
                            fa_b.append(" [members=");
                            fa_b.append(std::to_string(cluster_acc_cnt[cid]));
                            fa_b.push_back(']');
                        }
                        fa_b.push_back('\n');

                        uint32_t rep_rlen = 0;
                        append_wrapped_clean_sequence(fa_b, wr.seq_body, opts.line_width, rep_rlen);

                        if (fp_sum != nullptr) {
                            std::string_view src_acc = str_pool.view(title_src_acc_ref[cid]);
                            if (src_acc.empty()) src_acc = !inline_win_acc.empty() ? inline_win_acc : rep_acc;
                            sum_b.append(rep_acc);
                            sum_b.push_back('\t');
                            sum_b.append(std::to_string(cluster_seq_cnt[cid]));
                            sum_b.push_back('\t');
                            sum_b.append(std::to_string(cluster_acc_cnt[cid]));
                            sum_b.push_back('\t');
                            sum_b.append(std::to_string(rep_rlen));
                            sum_b.push_back('\t');
                            sum_b.append(src_acc);
                            sum_b.push_back('\t');
                            sum_b.append(win_title);
                            sum_b.push_back('\n');
                        }
                    }
                }
            }

            for (int t = 0; t < eff_t; ++t) {
                fwrite_exact_fp(fp_fa, th_fa_bufs[static_cast<size_t>(t)].data(),
                                th_fa_bufs[static_cast<size_t>(t)].size(), opts.out_fasta.string());
                if (fp_mem != nullptr) {
                    fwrite_exact_fp(fp_mem, th_mem_bufs[static_cast<size_t>(t)].data(),
                                    th_mem_bufs[static_cast<size_t>(t)].size(), opts.out_members_tsv.string());
                }
                if (fp_sum != nullptr) {
                    fwrite_exact_fp(fp_sum, th_sum_bufs[static_cast<size_t>(t)].data(),
                                    th_sum_bufs[static_cast<size_t>(t)].size(), opts.out_summary_tsv.string());
                }
            }
        });

    if (fp_sum) std::fclose(fp_sum);
    if (fp_mem) std::fclose(fp_mem);
    std::fclose(fp_fa);

    stats.pass2_write_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_p20).count();
    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();

    if (opts.verbose) {
        std::cerr << "============= RabbitYClust ClusteredNR Post-Processor Summary =============\n"
                  << "Input FASTA Records         : " << stats.total_fasta_records
                  << " (expanded Ctrl-A accessions: " << stats.total_expanded_accessions << ")\n"
                  << "Total Clusters (nr_cluster) : " << stats.total_clusters << "\n"
                  << "Promoted Same-Seq Rep IDs   : " << stats.promoted_same_seq_rep_ids << "\n"
                  << "Upgraded Cluster Titles     : " << stats.upgraded_homolog_titles << "\n"
                  << "Informative Cluster Titles  : " << stats.non_hypothetical_clusters << " / "
                  << stats.total_clusters << " (" << std::fixed << std::setprecision(2)
                  << (100.0 * static_cast<double>(stats.non_hypothetical_clusters) /
                      static_cast<double>(std::max<uint64_t>(1ULL, stats.total_clusters)))
                  << "%)\n"
                  << "Stage Timings               : LoadTSV=" << std::setprecision(3) << stats.load_tsv_seconds
                  << "s, Pass1Score=" << stats.pass1_score_seconds
                  << "s, Pass2Write=" << stats.pass2_write_seconds
                  << "s (Total=" << stats.total_seconds << "s)\n"
                  << "===========================================================================\n";
    }

    return stats;
}

}  // namespace yclust::tools
