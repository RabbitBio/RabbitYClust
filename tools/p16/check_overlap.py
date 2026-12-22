"""Exercise rotation during overlapped verification with separate OMP/MPI builds."""
import argparse
from pathlib import Path
import re
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
from test_mpi_cache import fixture
from test_mpi_parity import check_rounds, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", required=True)
    parser.add_argument("--mpi", required=True)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--mpirun-args", default="")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="yclust-rotate-") as tmp:
        root = Path(tmp).resolve()
        fasta = root / "test.fa"
        fixture(fasta)
        # Trigger multiple windows even with two ranks sharing a shard group.
        fasta.write_bytes(fasta.read_bytes() * 4)
        common = ["--force-64bit", "--keep-descriptions", "--fast", "--no-cascade"]
        reference = run(args, root / "cpu", fasta, 0.90, 0, False, common)
        for ranks, shm in ((3, 1), (6, 2)):
            out = root / f"mpi{ranks}"
            flags = common + ["--mpi-local-cc", "--mpi-shm-size", str(shm),
                              "--mpi-cache-mib", "1", "--mpi-sequence-packed",
                              "--mpi-bucket-window-batches", "1", "--mpi-bucket-rotate",
                              "--mpi-bucket-profile", "--mpi-parallel-buckets", "--mpi-bucket-overlap"]
            if run(args, out, fasta, 0.90, ranks, False, flags) != reference:
                raise RuntimeError(f"Output mismatch with {ranks} ranks")
            check_rounds(root / "cpu", out)
            log = (out / "run.log").read_text()
            launches = re.findall(r"\[MPI bucket profile\] rank=(\d+).*? launched=(\d+)", log)
            if ("window_batches=1 rotate=1" not in log
                    or {int(i) for i, count in launches if int(count)} != set(range(ranks))):
                raise RuntimeError(f"Rotation with concurrent verification missing on {ranks} ranks")
            print(f"ranks={ranks} shm={shm} rounds=match tsv={reference[0]} fasta={reference[1]}")
            print("Worker launches by rank", launches)


if __name__ == "__main__":
    main()
