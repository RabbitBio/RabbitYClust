"""Check bounded MPI access to resident shards against OpenMP output."""
import argparse
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import subprocess
import tempfile

from test_mpi_parity import check_lsh, run, sha256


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


def check_resident(path, budget):
    text = (path / "run.log").read_text(errors="replace")
    if ("(partitioned input)" not in text or "transport=packed" not in text
            or any(marker in text for marker in ("Sequence cache: file", "rank 0 replica",
                                                 "[MPI] Input replica:", "[MPI] Replica ready:"))):
        raise RuntimeError("Expected packed owner replies without replicas in {}".format(path))
    records = re.findall(r"\[P13\] RMA (.*)", text)
    if len(records) != 1:
        raise RuntimeError("Missing or duplicate transport counters in {}".format(path))
    counts = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", records[0])}
    if not (0 < counts["peak_cache_bytes"] <= budget << 20
            and 0 < counts["bucket_records"] <= counts["records"]
            and 0 < counts["bucket_bytes"] <= counts["packed_bytes"]
            and counts["packed_requests"] > 0):
        raise RuntimeError("Owner payload or cache budget mismatch in {}".format(path))
    return text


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
                # Exercise overlap with 64-bit ordinals and a length overflow.
                extra += ["--mpi-parallel-buckets", "--mpi-bucket-on-demand", "--mpi-bucket-overlap"]
            if ranks == 3 and budget == 1:
                # Ragged grid with owner-packed replies.
                extra += ["--mpi-group-size", "2"]
            hashes = run(args, path, db, 0.90, ranks, False, extra)
            text = check_resident(path, budget)
            if demand and "Bucket options: parallel=1 on_demand=1" not in text:
                raise RuntimeError("Unexpected bucket path in {}".format(path))
            if hashes != reference:
                raise RuntimeError("TSV or representative FASTA differs from CPU in {}".format(path))
            check_lsh(root / "cpu", path)
            print(path.name, "TSV", hashes[0], "FASTA", hashes[1], flush=True)

    # FASTA has no backing archive. A small budget must work there too.
    path = root / "split-fasta"
    extra = flags + ["--mpi-shm-size", "1", "--mpi-cache-mib", "1"]
    if run(args, path, fasta, 0.90, 3, False, extra) != reference:
        raise RuntimeError("Low-budget FASTA output differs from CPU")
    check_resident(path, 1)
    check_lsh(root / "cpu", path)

    # A truncated owner shard must still fail during collective ingestion.
    broken = root / "truncated.dist_aastore"
    shutil.copytree(str(db), str(broken))
    with (broken / shards[-1]).open("r+b") as shard:
        shard.truncate(128)
    logfile = root / "truncated.log"
    with logfile.open("w") as log:
        failed = subprocess.run(launcher + ["easy-cluster", "-i", str(broken),
                                            "-o", str(root / "truncated.tsv"), "-t", str(args.threads),
                                            "--mpi-shm-size", "1", "--mpi-cache-mib", "1"],
                                env=env, stdout=log, stderr=subprocess.STDOUT, timeout=20)
    if not failed.returncode or "Invalid .dist_aastore shard" not in logfile.read_text(errors="replace"):
        raise RuntimeError("Expected controlled failure in {}".format(logfile))

    # Each owner can read its own input. The coordinator has no filesystem
    # access to the other two shards after the manifest is distributed.
    partial = root / "partial.dist_aastore"
    partial.mkdir()
    shutil.copy(db / "manifest.txt", partial)
    (partial / shards[0]).parent.mkdir(parents=True)
    (partial / shards[0]).symlink_to(db / shards[0])
    path = root / "split-mount"
    path.mkdir()
    outputs = [path / "clusters.tsv", path / "representatives.fa"]
    shared = [args.mpi, "easy-cluster", "-o", str(outputs[0]), "--rep-fasta", str(outputs[1]),
              "--tmp-dir", str(path), "-s", "0.90", "--cov", "0.80", "--cov-mode", "0",
              "--cluster-mode", "0", "-t", str(args.threads), "--no-progress"] + extra + ["-i"]
    split = launcher[:-3] + ["-np", "1"] + shared + [str(partial), ":", "-np", "2"] + shared + [str(db)]
    with (path / "run.log").open("w") as log:
        subprocess.run(split, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=90, check=True)
    check_resident(path, 1)
    check_lsh(root / "cpu", path)
    if [sha256(output) for output in outputs] != reference:
        raise RuntimeError("Owner-local input mounts changed the output")

    # Exercise overwrite protection only on a disposable copy.
    before = (broken / "manifest.txt").read_bytes()
    with (root / "overwrite.log").open("w") as log:
        failed = subprocess.run(launcher + ["makedb", "-i", str(broken), "-o", str(broken),
                                            "--overwrite", "--sharded-db"],
                                env=env, stdout=log, stderr=subprocess.STDOUT, timeout=20)
    if not failed.returncode or (broken / "manifest.txt").read_bytes() != before:
        raise RuntimeError("Input database was overwritten")
    print("Resident shards match CPU, including owner-local mounts. Invalid inputs and overwrites rejected.")
    if not args.output:
        shutil.rmtree(str(root))


if __name__ == "__main__":
    main()
