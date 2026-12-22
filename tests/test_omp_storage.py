"""Compare OpenMP storage modes. Run with python3 tests/test_omp_storage.py <yclust>."""
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile


def fixture(path):
    rng = random.Random(4251)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    change = str.maketrans(alphabet, alphabet[1:] + alphabet[0])
    records = []
    # More than 1 MiB of decoded members. Disjoint substitutions give each
    # star leaf 93.75% identity to the center and 87.5% to other leaves.
    for family in range(960):
        center = "".join(rng.choice(alphabet) for _ in range(256))
        seq = center
        records.append((f"f{family}_0", center))
        for i in range(1, 8):
            if family % 8 == 0:
                seq = center  # Other families accumulate changes along a chain.
            start = 24 + 28 * (i - 1)
            seq = seq[:start] + seq[start:start + 16].translate(change) + seq[start + 16:]
            records.append((f"f{family}_{i}", seq))
    # Include an exact duplicate tie and a large enough family for MegaHub.
    records.extend((f"dup{i}", records[0][1]) for i in range(20))
    rng.shuffle(records)
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    return len(records)


def run(root, similarity, storage, budget, expected, count):
    prefix = f"{similarity}-{storage}"
    tsv, fasta = (root / (prefix + suffix) for suffix in (".tsv", ".fa"))
    cmd = [sys.argv[1], "easy-cluster", "-i", str(root / "input.fa"),
           "-o", str(tsv), "--rep-fasta", str(fasta), "--tmp-dir", str(root),
           "-s", similarity, "-t", "4", "--no-progress", "--storage", storage,
           "--memory-limit", budget, "--final-buffer-mib", "1"]
    if similarity == "0.50":
        cmd += ["--radix-bits", "1"]
    env = {k: v for k, v in os.environ.items() if k not in ("YCLUST_AA_MODE", "YCLUST_AA_IO_BASE")}
    proc = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True)
    if proc.returncode or f"[Storage] mode={expected}" not in proc.stdout:
        raise RuntimeError(f"{prefix} expected {expected} (exit {proc.returncode})\n{proc.stdout}")
    if similarity == "0.90" and storage == "full" and not re.search(r"fast_stars=[1-9]", proc.stdout):
        raise RuntimeError(f"No star was resolved in the reference run\n{proc.stdout}")
    if expected == "disk":
        lines = [line for line in proc.stdout.splitlines() if line.startswith("[AA final]")]
        stats = [{k: int(v) for k, v in re.findall(r"(\w+)=(\d+)\b", line)} for line in lines]
        if not any(s["saved_members"] for s in stats) or not any(s["prefetches"] for s in stats):
            raise RuntimeError(f"Expected early resolution and prefetch\n{lines}")
        for s in stats:
            if (s["members"] != s["saved_members"] + s["unique"] + s["oversize_members"]
                    or s["residues"] != s["saved_residues"] + s["loaded_residues"] + s["oversize_residues"]
                    or s["peak_buffers"] > s["budget"]):
                raise RuntimeError(f"Invalid batch accounting {s}")
    result = tsv.read_bytes(), fasta.read_bytes()
    rows = result[0].splitlines()
    reps = {row.split(b"\t")[1] for row in rows}
    if len(rows) != count or not 1 < len(reps) < count or len(reps) != result[1].count(b">"):
        raise RuntimeError(f"{prefix} has incomplete or trivial clustering output")
    return result


def main(root):
    count = fixture(root / "input.fa")
    for similarity, budget, expected in [("0.90", "0", "disk"), ("0.50", "32", "full")]:
        reference = run(root, similarity, "full", "32", "full", count)
        for mode, limit, selected in [("disk", "32", "disk"), ("auto", budget, expected)]:
            actual = run(root, similarity, mode, limit, selected, count)
            for name, a, b in zip(("TSV", "FASTA"), reference, actual):
                if a != b:
                    raise RuntimeError(f"{name} differs for s={similarity}, storage={mode}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp))
