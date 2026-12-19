#include "aastore/direct_io.hpp"
#include "aastore/store.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
using Words = std::vector<uint64_t>;
constexpr size_t n = 1027;  // 16 full bitmap words and a partial word.
const Words cuts{32, 64, 65, 128, 256, 512, 513, 1024, n};

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template<class Error, class F>
void expect_throw(F action) {
    try {
        action();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("expected exception was not propagated");
}

std::vector<std::string> make_input(const std::filesystem::path& root) {
    std::filesystem::create_directories(root);
    check(std::filesystem::is_empty(root), "use an empty test directory");
    const auto fasta = root / "input.fa";
    std::ofstream out(fasta);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    std::vector<std::string> sequences(n);
    for (size_t id = 0; id < n; ++id) {
        const size_t length = 65 + (id * 31) % 139;
        for (size_t j = 0; j < length; ++j)
            sequences[id] += "ACDEFGHIKLMNPQRSTVWY"[(id + 7 * j) % 20];
        out << '>' << id << '\n' << sequences[id] << '\n';
    }
    out.close();
    aastore::BuildOptions options;
    options.write_names = options.write_descriptions = false;
    const auto built = aastore::build_fasta(fasta, root / "test.aastore", options);
    check(built.sequences == n, "wrong fixture size");
    return sequences;
}

struct Destinations {
    Words selected = Words((n + 63) / 64);
    std::vector<std::string> bytes = std::vector<std::string>(n);
    std::vector<char*> output = std::vector<char*>(n, nullptr);

    Destinations(const Words& ids, const std::vector<std::string>& input) {
        for (const auto id : ids) {
            selected[id / 64] |= uint64_t{1} << (id % 64);
            bytes[id].assign(input[id].size() + 2, '#');
            output[id] = bytes[id].data() + 1;
        }
    }
};

void verify(const aastore::Store& store, const std::vector<std::string>& input,
            const Words& ids, aastore::ReadOptions options, bool merge) {
    Destinations dst(ids, input);
    // Force either one read over all cuts, or one range per selected ID.
    const auto limit = merge ? store.packed_bytes() : 1;
    options.merge_gap_bytes = merge ? limit : 0;
    options.max_merged_range_bytes = options.max_exact_merged_range_bytes = limit;
    std::atomic<size_t> published{0};
    std::atomic_flag publishing = ATOMIC_FLAG_INIT;
    std::atomic<uint64_t> workers{0};
    const auto before = aastore::direct_io::snapshot();
    store.get_into_ready(dst.selected, dst.output.data(), cuts, options,
        [&](size_t b, uint64_t selected, uint64_t ranges) {
            check(!publishing.test_and_set(), "concurrent publication");
            check(b < cuts.size() && b == published.load(), "out-of-order or duplicate cut");
            const size_t begin = b ? cuts[b - 1] : 0;
            uint64_t requested = 0;
            // Inspect immediately, while other workers can still be decoding.
            for (size_t id = begin; id < cuts[b]; ++id) {
                if (!dst.output[id]) continue;
                ++requested;
                check(dst.bytes[id] == "#" + input[id] + "#", "incomplete or oversized decode");
            }
            check(selected == requested, "incorrect per-cut ID count");
            const bool first_range = !ids.empty() && begin <= ids.front() && ids.front() < cuts[b];
            check(ranges == (merge ? uint64_t(first_range) : requested),
                  "range split or counted twice at a cut");
            std::this_thread::yield();
            ++published;
            publishing.clear();
        },
        [&](size_t t) {
            check(t < options.threads, "unexpected worker index");
            workers.fetch_or(uint64_t{1} << t);
        });
    check(published == cuts.size(), "unpublished suffix");
    check(workers == (uint64_t{1} << options.threads) - 1, "worker initialization missed");
    if (aastore::direct_io::enabled()) {
        const auto calls = aastore::direct_io::snapshot().calls - before.calls;
        check(calls == (merge && !ids.empty() ? 1 : ids.size()), "unexpected direct pread count");
    }
}

void check_errors(const aastore::Store& store, const std::vector<std::string>& input,
                  const Words& ids, const aastore::ReadOptions& opts) {
    Destinations dst(ids, input);
    const auto discard = [](size_t, uint64_t, uint64_t) {};
    expect_throw<std::invalid_argument>([&] {
        store.get_into_ready(dst.selected, dst.output.data(), {32, 32, n}, opts, discard, {});
    });
    struct WorkerError {};
    expect_throw<WorkerError>([&] {
        store.get_into_ready(dst.selected, dst.output.data(), cuts, opts, discard,
            [](size_t t) { if (t == 1) throw WorkerError{}; });
    });
    struct PublishError {};
    std::atomic<size_t> calls{0};
    expect_throw<PublishError>([&] {
        store.get_into_ready(dst.selected, dst.output.data(), cuts, opts,
            [&](size_t b, uint64_t, uint64_t) {
                ++calls;
                if (b == 3) throw PublishError{};
            }, {});
    });
    check(calls == 4, "publication continued after callback failed");
}
}  // namespace

int main(int argc, char** argv) try {
    check(argc == 2, "usage: ready_test EMPTY_DIRECTORY");
    const std::filesystem::path root(argv[1]);
    const auto sequences = make_input(root);
    aastore::Store store(root / "test.aastore");
    aastore::ReadOptions opts;
    opts.io_backend = aastore::IoBackend::Pread;
    opts.threads = 16;
    verify(store, sequences, {}, opts, true);
    verify(store, sequences, {63, 64, 65, 511, 512, 1023, 1026}, opts, true);
    Words sparse;
    for (size_t i = 0; i < n; i += 2) sparse.push_back(i);
    verify(store, sequences, sparse, opts, false);
    check_errors(store, sequences, sparse, opts);
    // A failed publication must not poison the next call.
    opts.threads = 1;
    verify(store, sequences, sparse, opts, true);
    std::cout << "AAStore ready batches passed, direct=" << aastore::direct_io::enabled() << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
} catch (...) {
    std::cerr << "unexpected worker or callback error\n";
    return 1;
}
