"""Run with python3 tools/route_b/test_rounds.py /path/to/yclust."""
import argparse
import hashlib
import os
from pathlib import Path
import random
import subprocess
import tempfile


def fixture(path):
    rng = random.Random(1729)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    names = set()
    with path.open("w") as out:
        for group in range(12):
            base = "".join(rng.choices(alphabet, k=96 + 3 * group))
            # Exact twins guarantee collisions. Additional members straddle s=0.90.
            for i, edits in enumerate((0, 0, 2, 4, 8, 10, 15, 28)):
                seq = list(base)
                for pos in rng.sample(range(len(seq)), edits):
                    seq[pos] = rng.choice(alphabet.replace(seq[pos], ""))
                name = f"g{group}_{i}"
                names.add(name)
                out.write(f">{name}\n{''.join(seq)}\n")
    return names


def check(exe, tmp):
    names = fixture(tmp / "tiny.fa")
    output = tmp / "out.tsv"

    def run(threads, *flags, error=None):
        if output.exists():
            output.unlink()
        args = [str(exe), "easy-cluster", "-i", "tiny.fa", "-o", output.name,
                "-s", "0.90", "-m", "16", "-t", str(threads), "--no-progress", *flags]
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                   CUDA_VISIBLE_DEVICES="")
        result = subprocess.run(args, cwd=tmp, env=env, capture_output=True, text=True, timeout=90)
        log = result.stdout + result.stderr
        if error is not None:
            if result.returncode <= 0 or error not in log or output.exists():
                raise AssertionError(f"Expected rejection containing {error!r} for {args}\n{log}")
            return
        if result.returncode or not output.is_file():
            raise AssertionError(f"Failed {args}\n{log}")
        data = output.read_bytes()
        rows = [line.split("\t") for line in data.decode().splitlines()]
        reps = dict(rows)
        if (len(rows) != len(names) or set(reps) != names or
                any(reps.get(rep) != rep for rep in reps.values()) or
                not 1 < len(set(reps.values())) < len(names)):
            raise AssertionError(f"Invalid or trivial partition for {args}\n{log}")
        return data

    if run(4) != run(4, "--lsh-round-batch", "1", "--lsh-round-workers", "1"):
        raise AssertionError("Explicit batch 1 changed the default TSV")
    for batch in ("2", "4", "8", "all"):
        reference = None
        for threads in (4, 8):
            for workers in ("1", "2"):
                data = run(threads, "--lsh-round-batch", batch, "--lsh-round-workers", workers)
                if reference is None:
                    reference = data
                elif reference != data:
                    raise AssertionError(f"TSV mismatch for B{batch}, t={threads}, workers={workers}")
        print(f"B{batch} identical for t=4/8, workers=1/2, SHA256 {hashlib.sha256(reference).hexdigest()}")

    for flag in ("--gpu", "--ordered-uf", "--no-edge-validate"):
        run(4, "--lsh-round-batch", "2", flag, error=flag)
    run(4, "--lsh-round-batch", "2", "--force-mpi", error="OpenMP")
    run(4, "--lsh-round-batch", "3", error="--lsh-round-batch")
    run(4, "--lsh-round-workers", "2", error="--lsh-round-workers")
    run(4, "--lsh-round-batch", "2", "--lsh-round-workers", "-1", error="--lsh-round-workers")
    print("Default mode and incompatible CLI options passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("yclust", type=Path)
    with tempfile.TemporaryDirectory(prefix="yclust-rounds-") as root:
        check(parser.parse_args().yclust.resolve(strict=True), Path(root))
