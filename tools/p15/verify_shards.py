#!/usr/bin/env python3
"""Run P12 parity checks with streamed, manifest-ordered MPI output shards."""

import hashlib
from pathlib import Path
import re
import sys

# For a standalone cluster deployment copy tools/p12/verify.py alongside this file.
if not Path(__file__).with_name("verify.py").is_file():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "p12"))
import verify
from verify import require


FORMATS = {
    # kind, file prefix, suffix, lines per record, OpenMP counter
    "out.tsv": ("cluster_tsv", "part", "tsv", 1, "Total Sequences"),
    "reps.fa": ("rep_fasta", "rep_part", "fasta", 2, "Total Clusters"),
}


def compare_shards(left, right):
    kind, prefix, suffix, lines_per_record, counter = FORMATS[left.name]
    text, rounds = verify.parse(left.parent)
    require(len(rounds) == 10, "Expected 10 NR100M rounds")
    counts = re.findall(counter + r"\s*:\s*(\d+)", text)
    require(len(counts) == 1, f"Expected one {counter} in OpenMP log")
    records = int(counts[0])
    size = left.stat().st_size
    lines = (right / "manifest.txt").read_text().splitlines()
    parts = len(lines) - 5
    require(parts > 0 and lines[:5] == [
        "magic YCLUST_SHARDED_OUTPUT_V1", f"kind {kind}", f"num_parts {parts}",
        f"total_records {records}", f"total_bytes {size}",
    ], f"Invalid manifest or totals for {right}")

    total = 0
    digest = hashlib.sha256()
    with left.open("rb") as ref:
        for i, line in enumerate(lines[5:]):
            tag, index, count, length, name = line.split()
            expected = f"group_{i // 256:04d}/{prefix}_{i:06d}.{suffix}"
            require((tag, index, name) == ("part", str(i), expected),
                    f"Wrong part order or name for {kind} part {i}")
            part = right / name
            count, length = int(count), int(length)
            require(part.stat().st_size == length, f"Wrong size for {part}")
            offset, newlines, last = ref.tell(), 0, b""
            with part.open("rb") as src:
                for block in iter(lambda: src.read(4 << 20), b""):
                    pos = ref.tell()
                    require(ref.read(len(block)) == block,
                            f"Difference in {part} at block starting at global offset {pos}")
                    digest.update(block)
                    newlines += block.count(b"\n")
                    last = block[-1:]
            require(ref.tell() - offset == length and (not length or last == b"\n")
                    and newlines == count * lines_per_record, f"Wrong record boundary/count in {part}")
            total += count
            print(f"{name}  offset={offset}  records={count}  bytes={length}  identical",
                  file=sys.stderr, flush=True)
        require(total == records and ref.tell() == size and not ref.read(1),
                f"Incomplete output for {right}")
    print(f"{left.name}  bytes={size}  sha256={digest.hexdigest()}  identical")


if __name__ == "__main__":
    # Keep the same CLI, CC validation, CSV and stdout receipts as verify.py.
    verify.compare = compare_shards
    verify.main()
