"""Compare file-backed MPI sequence access with resident MPI and CPU output."""
import argparse
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import subprocess
import tempfile

from test_mpi_parity import check_lsh, run


def fixture(path):
    # Over 3 MiB packed. Even with two ranks, the remote half exceeds 1 MiB.
    rng = random.Random(19239)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    families = ["".join(rng.choices(alphabet, k=1280 + i % 13)) for i in range(2048)]
    with path.open("w") as out:
        # Put a duplicate pair on opposite shards so the surviving bucket
        # needs a remote length that cannot be stored in compact_len.
        long_sequence = "".join(rng.choices(alphabet, k=70003))
        long_record = ">long length overflow\n{}\n".format(long_sequence)
        out.write(long_record)
        for copy in range(2):
            for i, seq in enumerate(families):
                if copy:
                    variant = list(seq)
                    for j in range(7, len(seq), 79):
                        variant[j] = "A" if seq[j] != "A" else "G"
                    seq = "".join(variant)
                out.write(">family{}_{} source copy {}\n{}\n".format(i, copy, copy, seq))
        out.write(">long_copy length overflow\n{}\n".format(long_sequence))
        out.write(">short below minimum\nACD\n")
    return long_record.encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", required=True)
    parser.add_argument("--mpi", required=True)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--mpirun-args", default="")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--output", type=Path, help="Retain inputs, logs and outputs here")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("Threads must be positive")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="yclust-cache-", dir=args.output)).resolve()
    print("Run directory:", root, flush=True)
    fasta = root / "input.fa"
    long_record = fixture(fasta)
    db = root / "input.dist_aastore"
    launcher = [args.mpirun] + shlex.split(args.mpirun_args) + ["-np", "3", args.mpi]
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), CUDA_VISIBLE_DEVICES="")
    with (root / "makedb.log").open("w") as log:
        subprocess.run(launcher + ["makedb", "--sharded-db", "--keep-descriptions",
                                   "-i", str(fasta), "-o", str(db), "-t", str(args.threads)],
                       env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    shards = [line.split()[3] for line in (db / "manifest.txt").read_text().splitlines()
              if line.startswith("shard ")]
    if len(shards) != 3 or not all((db / name).stat().st_size for name in shards):
        raise RuntimeError("Expected three nonempty shards in {}".format(db))

    flags = ["--force-64bit", "--keep-descriptions", "--fast", "--no-cascade"]
    reference = run(args, root / "cpu", fasta, 0.90, 0, False, flags)
    if long_record not in (root / "cpu" / "representatives.fa").read_bytes():
        raise RuntimeError("Missing long representative or its description")
    for ranks in (2, 3):  # Repartition across archive boundaries, then load one shard per rank.
        for budget, prefetch, demand in ((256, True, False), (1, False, False), (1, True, False),
                                          (1, True, True), (256, True, True)):
            path = root / "np{}-{}MiB{}{}".format(ranks, budget, "-prefetch" if prefetch else "",
                                                  "-demand" if demand else "")
            extra = flags + ["--mpi-shm-size", "1", "--mpi-cache-mib", str(budget)]
            if prefetch:
                extra += ["--mpi-prefetch"]
            if demand:
                # Try the pipeline with 64-bit ordinals and a length overflow.
                # The mixed grid and resident cases must fall back safely.
                extra += ["--mpi-parallel-buckets", "--mpi-bucket-on-demand", "--mpi-bucket-overlap"]
            if ranks == 3 and budget == 1:
                # Ragged two-hop grid, including a length-only response leg.
                extra += ["--mpi-group-size", "2"]
            hashes = run(args, path, db, 0.90, ranks, False, extra)
            text = (path / "run.log").read_text(errors="replace")
            file_cache = "Sequence cache: file" in text
            if demand and ("Bucket options: parallel=1 on_demand={}".format(int(file_cache)) not in text
                           or ("Bucket pull:" in text) != file_cache):
                raise RuntimeError("Unexpected bucket path in {}".format(path))
            if demand and file_cache and not re.search(r"fallback_batches=[1-9]", text):
                raise RuntimeError("Missing length-overflow fallback in {}".format(path))
            if file_cache != (budget == 1):
                raise RuntimeError("Unexpected sequence cache path in {}".format(path))
            if file_cache:
                capacity = int(re.search(r"file, capacity=(\d+)", text).group(1))
                pages, fills = map(int, re.search(r"max pages/rank=(\d+), total fills=(\d+)", text).groups())
                if not (0 < capacity <= budget << 20 and 0 < pages * 1024 <= capacity and fills > pages * ranks):
                    raise RuntimeError("Cache budget or eviction check failed in {}".format(path))
                reserve = int(re.search(r"prefetch capacity=(\d+)", text).group(1))
                counters = re.search(r"Sequence prefetch: records=(\d+), packed bytes=(\d+), "
                                     r"rank 0 records=(\d+), peak bytes/rank=(\d+)", text)
                if not prefetch:
                    if counters or reserve or capacity < (budget << 20) // 2:
                        raise RuntimeError("Default cache did not retain the page budget in {}".format(path))
                else:
                    if not counters:
                        raise RuntimeError("Missing owner prefetch counters in {}".format(path))
                    records, packed, root_reads, high = map(int, counters.groups())
                    if not (0 < root_reads < records and packed > 0 and 0 < high <= reserve
                            and capacity + reserve <= budget << 20):
                        raise RuntimeError("Owner prefetch or combined capacity check failed in {}".format(path))
            elif "Sequence prefetch:" in text:
                raise RuntimeError("File-backed prefetch used on the resident path")
            if hashes != reference:
                raise RuntimeError("TSV or representative FASTA differs from CPU in {}".format(path))
            check_lsh(root / "cpu", path)
            print(path.name, "TSV", hashes[0], "FASTA", hashes[1], flush=True)

    # A truncated remote shard must fail without leaving peers stuck in collectives.
    broken = root / "truncated.dist_aastore"
    shutil.copytree(str(db), str(broken))
    with (broken / shards[-1]).open("r+b") as shard:
        shard.truncate(128)
    for source, label, expected in [(broken, "truncated", "Invalid .dist_aastore shard"),
                                    (fasta, "over-budget", "makedb --sharded-db")]:
        logfile = root / (label + ".log")
        with logfile.open("w") as log:
            failed = subprocess.run(launcher + ["easy-cluster", "-i", str(source),
                                                "-o", str(root / (label + ".tsv")), "-t", str(args.threads),
                                                "--mpi-shm-size", "1", "--mpi-cache-mib", "1"],
                                    env=env, stdout=log, stderr=subprocess.STDOUT, timeout=20)
        if not failed.returncode or expected not in logfile.read_text(errors="replace"):
            raise RuntimeError("Expected controlled failure in {}".format(logfile))
    # Rank 0 can read its own shard, but its mount is missing the other
    # two. Owners validate their own files before the length-table pass.
    partial = root / "partial.dist_aastore"
    partial.mkdir()
    shutil.copy(db / "manifest.txt", partial)
    (partial / shards[0]).parent.mkdir(parents=True)
    (partial / shards[0]).symlink_to(db / shards[0])
    shared = [args.mpi, "easy-cluster", "-o", str(root / "partial.tsv"),
              "--mpi-shm-size", "1", "--mpi-cache-mib", "1", "-t", str(args.threads), "-i"]
    split = launcher[:-3] + ["-np", "1"] + shared + [str(partial), ":", "-np", "2"] + shared + [str(db)]
    logfile = root / "partial.log"
    with logfile.open("w") as log:
        failed = subprocess.run(split, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=20)
    if not failed.returncode or "rank 0: " + str(partial) not in logfile.read_text(errors="replace"):
        raise RuntimeError("Expected a collective cache initialization failure in {}".format(logfile))

    # Exercise overwrite protection only on a disposable copy.
    before = (broken / "manifest.txt").read_bytes()
    with (root / "overwrite.log").open("w") as log:
        failed = subprocess.run(launcher + ["makedb", "-i", str(broken), "-o", str(broken),
                                            "--overwrite", "--sharded-db"],
                                env=env, stdout=log, stderr=subprocess.STDOUT, timeout=20)
    if not failed.returncode or (broken / "manifest.txt").read_bytes() != before:
        raise RuntimeError("Input database was overwritten")
    print("Both cache paths match CPU. Bad inputs, incomplete mounts and overlapping paths rejected.")
    if not args.output:
        shutil.rmtree(str(root))


if __name__ == "__main__":
    main()
