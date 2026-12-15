"""Compare unmodified easy-cluster TSV and representative FASTA bytes.

Run outside mpirun, e.g.
  python3 tests/test_mpi_parity.py --cpu build/yclust --mpi build_mpi/yclust \
      --mpirun-args='--oversubscribe --bind-to none'
"""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import random
import shlex
import shutil
import subprocess
import tempfile


def fixture(path):
    """Interleave homologs, duplicate ties and truncations across input shards."""
    rng = random.Random(4251)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    records = []
    for family in range(20):
        length = 125 + family * 7
        ancestor = "".join(rng.choice(alphabet) for _ in range(length))
        variants = [ancestor, ancestor, ancestor[:length * 4 // 5],
                    ancestor[:length * 4 // 5 - 1], ancestor[:51] + "PKG" + ancestor[51:]]
        # One large family also exercises the capped pivot search in large buckets.
        for i in range(144 if family == 0 else 24):
            rate = (0.04, 0.09, 0.11, 0.28, 0.32, 0.48, 0.52, 0.59)[i % 8]
            seq = list(ancestor)
            for j in rng.sample(range(length), int(length * rate)):
                seq[j] = rng.choice(alphabet.replace(seq[j], ""))
            variants.append("".join(seq))
        for i, seq in enumerate(variants):
            records.append(">f{}_{} family {}\n{}\n{}\n".format(
                family, i, family, seq[:72], seq[72:]))
    rng.shuffle(records)
    path.write_text("".join(records))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    if not path.stat().st_size:
        raise RuntimeError("Empty output: {}".format(path))
    return h.hexdigest()


def run(args, path, fasta, threshold, ranks, forced, extra=()):
    path.mkdir()
    cmd = [args.cpu]
    if ranks:
        cmd = [args.mpirun] + shlex.split(args.mpirun_args) + ["-np", str(ranks), args.mpi]
    outputs = [path / "clusters.tsv", path / "representatives.fa"]
    cmd += ["easy-cluster", "-i", str(fasta), "-o", str(outputs[0]),
            "--rep-fasta", str(outputs[1]), "--tmp-dir", str(path),
            "-s", str(threshold), "--cov", "0.80", "--cov-mode", "0",
            "--cluster-mode", "0", "-t", str(args.threads), "--no-progress"]
    if forced:
        cmd.append("--force-mpi")
    cmd.extend(extra)
    log = path / "run.log"
    with log.open("w") as out:
        out.write(" ".join(shlex.quote(x) for x in cmd) + "\n")
        out.flush()
        subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, OMP_NUM_THREADS=str(args.threads),
                                CUDA_VISIBLE_DEVICES=""))
    text = log.read_text(errors="replace")
    if forced or ranks > 1:
        if not all(marker in text for marker in (
                "[MPI easy-cluster] Ingested ", "across {} MPI ranks on ".format(ranks),
                "MPI Summary ({} ranks x {} threads)".format(ranks, args.threads))):
            raise RuntimeError("Missing distributed execution evidence in {}".format(log))
    elif "MPI Summary (" in text or "LSH Grouping Time" not in text:
        raise RuntimeError("Missing ordinary execution evidence in {}".format(log))
    return [sha256(p) for p in outputs]


def check_input_order(args, root, fasta):
    """Cross the gzip wave boundary more than twice, with a partial last wave."""
    compressed = root / "many-waves.fa.gz"
    with gzip.open(str(compressed), "wt") as stream:
        for line in fasta.read_text().splitlines():
            if line.startswith(">"):
                stream.write(">  " + line[1:] + " " + ("d" * 35000) + "\r\n")
            else:
                stream.write(line.lower() + "-\r\n")
    flags = ["--keep-descriptions", "--force-64bit", "--mmseqs-tsv"]
    cpu = run(args, root / "gzip-cpu", compressed, 0.90, 0, False, flags)
    mpi = run(args, root / "gzip-mpi", compressed, 0.90, 2, False,
              flags + ["--mpi-shm-size", "1"])
    if cpu != mpi:
        raise RuntimeError("Compressed input output mismatch in {}".format(root))
    print("Multi-wave gzip, descriptions, non-shared shards and 64-bit IDs match.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", required=True, help="Reference yclust executable")
    parser.add_argument("--mpi", required=True, help="MPI-enabled yclust executable")
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--mpirun-args", default="", help="Extra launcher flags, shell quoted")
    parser.add_argument("--threads", type=int, default=2, help="Threads per process")
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2, 3, 4],
                        help="Rank counts. Both one-rank controls always run.")
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.90, 0.70, 0.50, 0.40])
    parser.add_argument("--fasta", type=Path, help="Use this FASTA instead of the fixture")
    parser.add_argument("--output", type=Path, help="Keep each run in a new directory here")
    args = parser.parse_args()
    if args.threads < 1 or min(args.ranks) < 1:
        parser.error("Threads and ranks must be positive")
    if not all(0.4 <= s <= 1 for s in args.thresholds):
        parser.error("Thresholds must be between 0.4 and 1")
    if args.fasta and not args.fasta.is_file():
        parser.error("Expected a FASTA file")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="yclust-parity-",
                                dir=str(args.output) if args.output else None)).resolve()
    print("Run directory:", root, flush=True)
    if args.fasta:
        fasta = args.fasta.resolve()
    else:
        fasta = root / "input.fa"
        fixture(fasta)
    cases = [("cpu", 0, False), ("np1", 1, False), ("np1-forced", 1, True)]
    cases.extend(("np{}".format(n), n, False) for n in sorted(set(args.ranks)) if n > 1)
    differences = []
    for index, threshold in enumerate(args.thresholds):
        for name, ranks, forced in cases:
            label = "{}-s{}-{}".format(index, threshold, name)
            hashes = run(args, root / label, fasta, threshold, ranks, forced)
            if not ranks:
                reference = hashes
            print(label, "TSV", hashes[0], "FASTA", hashes[1], flush=True)
            for ext, actual, expected in zip(("TSV", "FASTA"), hashes, reference):
                if actual != expected:
                    differences.append("{} {}".format(label, ext))
    if differences:
        raise SystemExit("Byte mismatches: {}\nRetained {}".format(", ".join(differences), root))
    if not args.fasta and 2 in args.ranks:
        check_input_order(args, root, fasta)
    print("All TSV and representative FASTA hashes match the CPU reference.")
    if not args.output:
        shutil.rmtree(str(root))


if __name__ == "__main__":
    main()
