#include "yclust/mpi/sequence_rma.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <unistd.h>

// The first owner has sparse short records and an overflow length.
// Only non-owners issue requests. Rank 0 must keep serving both clients
// while waiting for them to enter the final report collective.
int main(int argc, char** argv) {
    using namespace yclust;
    using namespace yclust::mpi;
    MpiSession session(&argc, &argv, MPI_THREAD_MULTIPLE);
    MpiGrid grid(MPI_COMM_WORLD, 0, 1);
    const auto require = [&](bool value) {
        if (value) return;
        std::cerr << "Sequence RMA mismatch on rank " << grid.rank() << '\n';
        MPI_Abort(grid.comm(), 1);
    };
    int id = getpid();
    MPI_Bcast(&id, 1, MPI_INT, 0, grid.comm());
    auto path = std::filesystem::temp_directory_path() / ("yclust-seq-rma-" + std::to_string(id) + ".fa");
    const auto record = [](size_t i) {
        std::string seq(i == 4096 ? 3400013 : 8 + i%29, 'A');
        for (size_t k = 0; k < seq.size(); ++k) seq[k] = "ACDEFGHIKLMNPQRSTVWY"[(i + k)%20];
        return seq;
    };
    if (!grid.rank()) {
        std::ofstream out(path);
        for (size_t i = 0; i <= 4096; ++i) out << '>' << i << '\n' << record(i) << '\n';
        require(out.good());
    }
    MPI_Barrier(grid.comm());
    DistSeqStore store;
    store.open_or_ingest(grid, path);
    require(store.global_num_sequences() == 4097);
    require(store.local_num_sequences() == (grid.rank() ? 0 : 4097));
    const auto exercise = [&](SequenceRma& remote) {
        std::vector<SequenceRma::Request> requests;
        for (int i = 4096; i >= 0; i -= 2) requests.push_back({make_global_id(0, i), 0});
        requests.push_back(requests.back());
        SequenceRma::Batches batch;
        remote.fetch(requests, batch, 0, 2, true);
        require(batch.size() == 1 && batch.front().size() == 2048);
        const auto& b = batch.front();
        for (size_t i = 0; i < b.size(); ++i) {
            std::string decoded(b.residue_lengths[i], ' ');
            DistSeqStore::unpack_5bit_sequence(b.packed_ptr(i), b.residue_lengths[i], decoded.data());
            require(local_of(b.gids[i]) == 2*i && decoded == record(2*i));
        }
        const auto long_id = make_global_id(0, 4096);
        // Issue known-length batches only on one requester. The other
        // requester proceeds to out-of-window reads independently.
        if (grid.rank() == 1) {
            for (int i = 1; i < 8; ++i) {
                requests = {{make_global_id(0, i), uint32_t(8 + i)}};
                remote.fetch(requests, batch, 0, 1, false);
                require(batch.size() == 1 && batch.front().size() == 1);
                std::string decoded(8 + i, ' ');
                DistSeqStore::unpack_5bit_sequence(batch.front().packed_ptr(0), decoded.size(), decoded.data());
                require(decoded == record(i));
            }
        }
        const auto expected = record(4096);
        #pragma omp parallel num_threads(2)
        {
            std::string decoded(remote.length(long_id), ' ');
            require(remote.decode(long_id, decoded.data()) == expected.size() && decoded == expected);
        }
        requests.clear();
        remote.fetch(requests, batch, 0, 1, false);
        require(batch.empty());
    };
    for (bool packed : {false, true}) {
        // A logical team of 32 selects two owner lanes. The 2,048 admitted
        // records exercise the parallel copy path even on this tiny fixture.
        SequenceRma remote(grid, store, 1ULL << 20, packed ? 32 : 2, false, packed);
        if (grid.rank()) exercise(remote);
        remote.report(true);
    }
    // The same row fits the cache now, but exceeds the 2 MiB packet cap.
    // The owner must reply directly from its immutable local sequence.
    {
        SequenceRma remote(grid, store, 4ULL << 20, 2, false, true);
        if (grid.rank() == 1) {
            std::vector<SequenceRma::Request> req{{make_global_id(0, 4096), 0}};
            SequenceRma::Batches batch;
            remote.fetch(req, batch, 0, 2, false);
            require(batch.size() == 1 && batch[0].size() == 1);
            std::string decoded(batch[0].residue_lengths[0], ' ');
            DistSeqStore::unpack_5bit_sequence(batch[0].packed_ptr(0), decoded.size(), decoded.data());
            require(decoded == record(4096));
        }
        // Other ranks enter the destructor while rank 1 is still fetching.
    }
    // Two remote owners per requester. Each sends over 9 MiB, so the
    // 2 MiB packets must reuse the eight slots. The middle 65,536-row
    // directory block straddles owners, with both owners spanning blocks.
    if (grid.size() == 3) {
        constexpr size_t rows = 65536 + 4;
        const auto payload = [](size_t id) {
            std::string seq(240 + id % 4, 'A');
            for (size_t k = 0; id; ++k, id /= 20)
                seq[k] = "ACDEFGHIKLMNPQRSTVWY"[id % 20];
            return seq;
        };
        if (!grid.rank()) {
            std::ofstream out(path);
            // Fixed-width names and a whole number of length cycles give
            // each FASTA byte partition exactly the same record count.
            for (size_t id = 0; id < 3 * rows; ++id)
                out << '>' << 1000000 + id << '\n' << payload(id) << '\n';
            require(out.good());
        }
        MPI_Barrier(grid.comm());
        store.open_or_ingest(grid, path);
        require(store.local_num_sequences() == rows);
        SequenceRma remote(grid, store, 32ULL << 20, 2, false, true, true);
        std::vector<SequenceRma::Request> requests;
        for (int peer = 2; peer >= 0; --peer) {
            if (peer == grid.rank()) continue;
            for (size_t i = rows; i-- > 0;)
                requests.push_back({make_global_id(peer, i), uint32_t(240 + i % 4)});
        }
        requests.push_back(requests.front());
        SequenceRma::Batches batches;
        remote.fetch(requests, batches, 0, 2, true);
        require(batches.size() == 3);
        size_t seen = 0;
        for (const auto& b : batches) {
            for (size_t i = 0; i < b.size(); ++i, ++seen) {
                const size_t peer = seen / rows + (seen / rows >= size_t(grid.rank()));
                const size_t local = seen % rows;
                require(b.gids[i] == make_global_id(peer, local));
                std::string decoded(b.residue_lengths[i], ' ');
                DistSeqStore::unpack_5bit_sequence(b.packed_ptr(i), b.residue_lengths[i], decoded.data());
                require(decoded == payload(peer * rows + local));
            }
        }
        require(seen == 2 * rows);
    }
    if (!grid.rank()) std::filesystem::remove(path);
}
