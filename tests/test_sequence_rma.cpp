#include "yclust/mpi/sequence_rma.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <unistd.h>

// The first owner has sparse short records and an overflow length.
// At least one other rank is empty. Only non-owners issue RMA operations.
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
        std::string seq(i == 4096 ? 1800013 : 8 + i%29, 'A');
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
    SequenceRma remote(grid, store, 1ULL << 20, 2, false);
    if (grid.rank()) {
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
        const auto expected = record(4096);
        #pragma omp parallel num_threads(2)
        {
            std::string decoded(remote.length(long_id), ' ');
            require(remote.decode(long_id, decoded.data()) == expected.size() && decoded == expected);
        }
        requests.clear();
        remote.fetch(requests, batch, 0, 1, false);
        require(batch.empty());
    }
    remote.report(true);
    if (!grid.rank()) std::filesystem::remove(path);
}
