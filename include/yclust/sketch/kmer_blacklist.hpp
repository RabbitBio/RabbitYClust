#pragma once

#include "yclust/core/profile.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace yclust {

// Cache-friendly open-addressing 64-bit hash set for O(1) high-frequency seed filtering.
class KmerBlacklist {
public:
    static constexpr uint64_t kEmptyKey = UINT64_MAX;

    KmerBlacklist() = default;

    void build(const std::vector<uint64_t>& encoded_seeds) {
        table_.clear();
        size_ = 0;
        if (encoded_seeds.empty()) {
            mask_ = 0;
            return;
        }
        size_t cap = 16;
        while (cap < encoded_seeds.size() * 2) cap <<= 1;
        mask_ = cap - 1;
        table_.assign(cap, kEmptyKey);

        for (uint64_t val : encoded_seeds) {
            if (val == kEmptyKey) continue;
            size_t slot = simd::murmur3_fmix64(val, 0x9e3779b97f4a7c15ULL) & mask_;
            while (table_[slot] != kEmptyKey) {
                if (table_[slot] == val) goto next_val;
                slot = (slot + 1) & mask_;
            }
            table_[slot] = val;
            ++size_;
        next_val:;
        }
    }

    // Encoding is shared with MPI, where only the coordinator needs file access.
    static std::vector<uint64_t> read_codes(std::istream& ifs, const SimilarityProfile& profile) {
        std::vector<uint64_t> codes;
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            std::string kmer;
            if (!(iss >> kmer)) continue;
            if (kmer.size() < profile.seed_span) continue;

            uint64_t win = 0;
            bool valid = true;
            const uint8_t slot_bits = profile.seed_plan.bits_per_slot;
            for (uint8_t i = 0; i < profile.seed_span; ++i) {
                const uint8_t c = profile.alphabet_lut[static_cast<unsigned char>(kmer[i])];
                if (c == kInvalidResidue) {
                    valid = false;
                    break;
                }
                win = (win << slot_bits) | c;
            }
            if (valid) {
                codes.push_back(simd::extract_seed_code(win, profile.seed_plan));
            }
        }
        return codes;
    }

    size_t load_from_file(const std::string& filepath, const SimilarityProfile& profile) {
        std::ifstream ifs(filepath);
        if (!ifs) return 0;
        build(read_codes(ifs, profile));
        return size_;
    }

    inline bool contains(uint64_t seed_code) const noexcept {
        if (table_.empty() || seed_code == kEmptyKey) return false;
        size_t slot = simd::murmur3_fmix64(seed_code, 0x9e3779b97f4a7c15ULL) & mask_;
        while (table_[slot] != kEmptyKey) {
            if (table_[slot] == seed_code) return true;
            slot = (slot + 1) & mask_;
        }
        return false;
    }

    bool empty() const noexcept { return size_ == 0; }
    size_t size() const noexcept { return size_; }

private:
    std::vector<uint64_t> table_;
    size_t mask_ = 0;
    size_t size_ = 0;
};

}  // namespace yclust
