"""Check P11 replicated-input MPI results against native OpenMP, outside mpirun.

  python3.12 tools/route_b/test_mpi.py --omp build/yclust --mpi build-mpi/yclust
  MPIRUN=/path/to/mpirun python3.12 tools/route_b/test_mpi.py --omp OMP --mpi MPI \
      --input nr1m.fa nr10m.aastore --out checks --reuse --cases b4 --threads 18

Synthetic runs use 11 final rounds, leaving partial batches for B2, B4 and B8.
External inputs use the production round counts and shared-memory settings.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile
import time


BATCH = {"legacy": None, "b2": "2", "b4": "4", "b8": "8", "all": "all"}
OUTPUTS = ("clusters.tsv", "representatives.fa")


def fixture(path):
    """Interleave exact ties, diverging families, indels and coverage boundaries."""
    rng = random.Random(11703)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    records = []
    for family in range(12):
        n = 125 + family * 5
        base = "".join(rng.choices(aa, k=n))
        variants = [base, base, base[:4*n//5], base[:4*n//5-1], base[:55] + "TPQ" + base[55:]]
        for rate in (0.02, 0.09, 0.11, 0.26, 0.32, 0.45, 0.51):
            seq = list(base)
            for pos in rng.sample(range(n), int(n * rate)):
                seq[pos] = rng.choice(aa.replace(seq[pos], ""))
            variants.append("".join(seq))
        for i, seq in enumerate(variants):
            records.append((f"f{family}_{i}", f"family {family} variant {i}", seq))
    rng.shuffle(records)
    path.write_text("".join(f">{name} {desc}\n{seq[:72]}\n{seq[72:]}\n"
                            for name, desc, seq in records))
    return {name: f">{name} {desc}" for name, desc, _ in records}


def check_fixture(directory, headers):
    rows = (directory / OUTPUTS[0]).read_text().splitlines()
    rep = dict(row.split("\t") for row in rows)
    roots = set(rep.values())
    if (len(rows) != len(headers) or rep.keys() != headers.keys()
            or not 1 < len(roots) < len(rows) or any(rep.get(r) != r for r in roots)):
        raise AssertionError(f"Invalid or trivial synthetic partition in {directory}")
    actual = [s for s in (directory / OUTPUTS[1]).read_text().splitlines() if s.startswith(">")]
    if sorted(actual) != sorted(headers[r] for r in roots):
        raise AssertionError(f"Representative names or descriptions lost in {directory}")


def digest(path):
    if path.is_file():
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()
    # Identify an AAStore by both the relative filenames and their contents.
    files = [(str(f.relative_to(path)), digest(f)) for f in sorted(path.rglob("*")) if f.is_file()]
    return hashlib.sha256(json.dumps(files).encode()).hexdigest()


def compare(path, reference):
    """Check actual bytes in bounded memory and retain a digest for the report."""
    h = hashlib.sha256()
    with path.open("rb") as actual, reference.open("rb") as expected:
        while True:
            block = actual.read(1 << 20)
            if block != expected.read(1 << 20):
                raise AssertionError(f"Byte mismatch in {path} vs {reference} at block {actual.tell() - len(block)}")
            if not block:
                return h.hexdigest()
            h.update(block)


def run(args, src, src_sha, case, threshold, ranks, directory, reference):
    exe = args.mpi if ranks else args.omp
    cmd = []
    if ranks:
        cmd += [os.environ.get("MPIRUN", "mpirun"), "--bind-to", "none", "--oversubscribe",
                "-np", str(ranks)]
    cmd += [str(exe), "easy-cluster", "-i", str(src), "-o", OUTPUTS[0],
            "--rep-fasta", OUTPUTS[1], "--keep-descriptions", "--tmp-dir", ".",
            "-s", str(threshold), "--cov", "0.80", "--cov-mode", "0", "--cluster-mode", "0",
            "-t", str(args.threads), "--no-progress"]
    if BATCH[case]:
        cmd += ["--lsh-round-batch", BATCH[case]]
    if args.wide:
        cmd.append("--force-64bit")
    if not args.input:
        cmd += ["-m", "11", "-r", "1"]
    force = False
    if ranks:
        cmd.append("--mpi-replicate-input")
        if args.shm_size:
            cmd += ["--mpi-shm-size", str(args.shm_size)]
        elif not args.input and case == "legacy" and ranks == 2:
            cmd += ["--mpi-shm-size", "1"]
        elif not args.input and case in ("b2", "b4") and ranks == 4:
            cmd += ["--mpi-shm-size", "2"]
            force = True

    config = dict(command=cmd, exe_sha256=digest(exe), input_sha256=src_sha, force_copy=force)
    report = directory / "run.json"
    if args.reuse and report.exists():
        row = json.loads(report.read_text())
        if row["config"] != config:
            raise ValueError(f"Configuration changed for {directory}, use a fresh --out")
        work = directory
    else:
        if directory.exists():
            raise FileExistsError(f"{directory} exists, use --reuse or a fresh --out")
        # A failed or interrupted launch keeps its log without becoming reusable.
        work = Path(tempfile.mkdtemp(prefix=directory.name + "-", dir=directory.parent))
        env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE",
                   CUDA_VISIBLE_DEVICES="")
        env.pop("YCLUST_TEST_FORCE_REPLICA_COPY", None)
        if force:
            env["YCLUST_TEST_FORCE_REPLICA_COPY"] = "1"
        print("Running", work, flush=True)
        start = time.monotonic()
        with (work / "run.log").open("w") as log:
            subprocess.run(cmd, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=None if args.input else 60)
        row = dict(case=case, threshold=threshold, ranks=ranks, threads=args.threads,
                   seconds=time.monotonic() - start, config=config, path=str(directory))

    log = (work / "run.log").read_text(errors="replace")
    if ranks:
        if "[MPI] Replica" not in log or (BATCH[case] and "[MPI] Round teams" not in log):
            raise AssertionError(f"Missing MPI replication or round team execution in {work}/run.log")
        transfer = re.search(r"Input replica: path=(\S+) nodes=(\d+).*max_received/node=(\d+)", log)
        if not transfer or (int(transfer[2]) > 1 and not int(transfer[3])):
            raise AssertionError(f"Missing replica traffic in {work}/run.log")
        if force and transfer[1] != "forced-copy":
            raise AssertionError("Forced replica did not rebuild shared data")
    elif not args.input and BATCH[case]:
        if "planned=11" not in log or (threshold == 0.5 and log.count("[RoundBatch]") < 2):
            raise AssertionError(f"Missing partial or cascade pass in {work}/run.log")

    hashes = {}
    for name in OUTPUTS:
        output = work / name
        if not output.stat().st_size:
            raise AssertionError(f"Empty output {output}")
        hashes[name] = compare(output, reference / name) if reference else digest(output)
    if work == directory:
        if hashes != row["sha256"]:
            raise AssertionError(f"Cached output changed in {work}")
    else:
        row["sha256"] = hashes
        (work / report.name).write_text(json.dumps(row, indent=2) + "\n")
        work.rename(directory)
    print(directory.name, *hashes.values(), flush=True)
    return row


def check_rejections(args, src, root):
    """A configuration error must release every MPI rank without writing output."""
    dest = root / "rejected.tsv"
    prefix = [os.environ.get("MPIRUN", "mpirun"), "--bind-to", "none", "--oversubscribe",
              "-np", "2", str(args.mpi), "easy-cluster", "-i", str(src), "-o", str(dest),
              "-t", "1", "--no-progress", "--lsh-round-batch", "4"]
    for flags, reason in [
        ([], "with --mpi-replicate-input"),
        (["--mpi-replicate-input", "--lsh-round-workers", "2"], "requires --lsh-round-workers 1"),
        (["--mpi-replicate-input", "--mpi-shm-size", "1", "--memory-limit", "0.000001"],
         "--memory-limit is only supported by OpenMP"),
    ]:
        result = subprocess.run(prefix + flags, cwd=root, env=dict(os.environ, OMP_NUM_THREADS="1"),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=30)
        if (result.returncode <= 0 or reason not in result.stdout or dest.exists()
                or "terminate called" in result.stdout or "MPI_ABORT" in result.stdout):
            raise AssertionError(f"Expected clean rejection for {flags}\n{result.stdout}")
    print("Unsupported MPI round settings and the OpenMP memory limit were rejected cleanly.")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omp", required=True, type=Path)
    p.add_argument("--mpi", required=True, type=Path)
    p.add_argument("--input", nargs="+", type=Path, help="FASTA or AAStore paths instead of the fixture")
    p.add_argument("--out", type=Path, help="Keep TSV, representative FASTA, logs and summary.json")
    p.add_argument("--reuse", action="store_true", help="Verify and reuse identical completed runs")
    p.add_argument("--threads", type=int, default=2, help="OpenMP threads per process")
    p.add_argument("--shm-size", type=int, default=0, help="Split physical nodes into SHM groups of this size")
    p.add_argument("--wide", action="store_true", help="Force 64-bit internal sequence numbers")
    p.add_argument("--ranks", nargs="+", type=int, default=[2, 4])
    p.add_argument("--cases", nargs="+", type=str.lower, choices=BATCH, default=list(BATCH))
    p.add_argument("--threshold", type=float, help="Default 0.90, or 0.50 for synthetic legacy and B4")
    args = p.parse_args()
    if args.threads < 1 or min(args.ranks) < 2 or args.shm_size < 0:
        p.error("Use positive threads and at least two MPI ranks")
    if args.threshold is not None and not 0.4 <= args.threshold < 1:
        p.error("Use a clustering threshold in [0.40, 1.00)")
    if args.reuse and not args.out:
        p.error("--reuse needs --out")
    args.omp, args.mpi = args.omp.resolve(strict=True), args.mpi.resolve(strict=True)
    root = args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix="yclust-p11-")).resolve()
    root.mkdir(exist_ok=True, parents=True)
    print("Results in", root, flush=True)
    tiny = root / "p11-fixture.fa"
    headers = None if args.input else fixture(tiny)
    if headers and not args.wide:
        check_rejections(args, tiny, root)
    results = []
    for path in args.input or [tiny]:
        src = path.resolve(strict=True)
        if src.is_dir() and root.is_relative_to(src):
            p.error("Choose an output directory outside the input AAStore")
        src_sha = digest(src)
        for case in dict.fromkeys(args.cases):
            threshold = args.threshold or (0.5 if headers and case in ("legacy", "b4") else 0.9)
            key = f"{src.name}-{src_sha[:10]}-{case}-s{threshold}-t{args.threads}"
            ref = root / f"{key}-omp"
            results.append(run(args, src, src_sha, case, threshold, 0, ref, None))
            if headers:
                check_fixture(ref, headers)
            for ranks in dict.fromkeys(args.ranks):
                dest = root / f"{key}-np{ranks}"
                results.append(run(args, src, src_sha, case, threshold, ranks, dest, ref))
                (root / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print("All requested TSV and representative FASTA files match OpenMP byte for byte.")
    if not args.out and not args.input:
        shutil.rmtree(root)


if __name__ == "__main__":
    main()
