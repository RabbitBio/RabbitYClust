"""Check rotated, overlapped verification with and without prefetch pruning."""
import argparse
from pathlib import Path
import re
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
from test_mpi_cache import fixture
from test_mpi_parity import bucket_traffic, check_rounds, run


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
            flags = common + ["--mpi-local-cc", "--mpi-shm-size", str(shm),
                              "--mpi-cache-mib", "1", "--mpi-sequence-packed",
                              "--mpi-bucket-window-batches", "1", "--mpi-bucket-rotate",
                              "--mpi-bucket-profile", "--mpi-parallel-buckets", "--mpi-bucket-overlap"]
            for prune in (0, 1):
                out = root / f"mpi{ranks}-prune{prune}"
                extra = ["--mpi-bucket-prune", "--mpi-bucket-sync-profile"] if prune else []
                if run(args, out, fasta, 0.90, ranks, False, flags + extra) != reference:
                    raise RuntimeError(f"Output mismatch in {out}")
                check_rounds(root / "cpu", out)
                log = (out / "run.log").read_text()
                launches = re.findall(r"\[MPI bucket profile\] rank=(\d+).*? launched=(\d+)", log)
                if (f"window_batches=1 rotate=1 prune={prune} sync={prune}" not in log
                        or {int(i) for i, count in launches if int(count)} != set(range(ranks))):
                    raise RuntimeError(f"Rotation with concurrent verification missing in {out}")
                traffic = bucket_traffic(out)
                print(f"ranks={ranks} shm={shm} prune={prune} rounds=match tsv={reference[0]} "
                      f"fasta={reference[1]} bucket_bytes={traffic['bucket_bytes']} "
                      f"miss_length={traffic['miss_length']} miss_decode={traffic['miss_decode']}")
                print("Worker launches by rank", launches)


if __name__ == "__main__":
    main()
