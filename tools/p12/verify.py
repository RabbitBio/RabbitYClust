#!/usr/bin/env python3
"""Check whole outputs and P12 telemetry for a single pass with one CC epoch per round."""

import argparse
import csv
import hashlib
import re
from pathlib import Path


def require(value, message):
    if not value:
        raise RuntimeError(message)


def compare(left, right):
    require(left.stat().st_size == right.stat().st_size > 0, f"Size mismatch or empty file: {left}")
    digest = hashlib.sha256()
    with left.open("rb") as a, right.open("rb") as b:
        while True:
            offset = a.tell()
            x, y = a.read(4 << 20), b.read(4 << 20)
            require(x == y, f"Difference in block starting at {offset} in {left.name}")
            if not x:
                break
            digest.update(x)
    print(f"{left.name}  bytes={offset}  sha256={digest.hexdigest()}  identical")


def parse(folder):
    text = (folder / "run.log").read_text(errors="replace")
    rounds = re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", text)
    require(rounds, f"No rounds in {folder}")
    return text, rounds


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("omp", type=Path)
    ap.add_argument("mpi", type=Path)
    ap.add_argument("--csv", type=Path, required=True)
    args = ap.parse_args()
    cpu, reference = parse(args.omp)
    log, actual = parse(args.mpi)
    require(reference == actual, "Bucket, cache, DP or CC counters differ")
    require("message exchange" in log and "[P12] distributed sketch" in log,
            "Missing sharded P12 execution")
    rows = []
    active = re.findall(r"\[P12\] distributed sketch rows=(\d+)", log)
    require(len(active) == 1, "This report requires a single LSH pass")
    count = int(active[0])
    lines = [line for line in log.splitlines() if "[P12] epoch=" in line]
    require(len(lines) == len(actual), "Expected one CC epoch per LSH round")
    subscriptions = 0
    for i, (line, (index, counters)) in enumerate(zip(lines, actual), start=1):
        row = {key: float(v) if key.endswith("_s") else int(v)
               for key, v in re.findall(r"(\w+)=([\d.]+)", line)}
        merged, remaining = map(int, re.search(r"merged=(\d+) -> components=(\d+)", counters).groups())
        require(row["epoch"] == i == int(index) + 1, f"Unexpected epoch {i}")
        require(count - remaining == row["merged"] == merged, f"Wrong merge count at {i}")
        require(row["I"] - row["U"] == row["H"] - row["S"], f"Wrong incidence count at {i}")
        require(row["B"] == row["H"] - row["J"] and 0 <= row["B"] <= row["E"],
                f"Invalid compression at {i}")
        require(row["notify"] <= subscriptions, f"Stale subscription at {i}")
        subscriptions += row["subscribe"] - row["notify"]
        row["subscriptions_after"] = subscriptions
        row["rho"] = (row["I"] - row["U"]) / row["U"] if row["U"] else 0
        row["eta"] = row["B"] / row["E"] if row["E"] else 0
        row["components"] = count = remaining
        rows.append(row)
    for pattern in [r"Total Clusters\s*:\s*(\d+)", r"Completed pass in .*? \(banded_dp=(\d+), fast_stars=(\d+)"]:
        expected = re.findall(pattern, cpu)
        require(expected and expected == re.findall(pattern, log), "Final clustering counters differ")
    for name in ["out.tsv", "reps.fa"]:
        compare(args.omp / name, args.mpi / name)
    with args.csv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"All {len(rows)} rounds match. Final CC count {count}.")
    print(" ".join(f"{key}={sum(row[key] for row in rows)}" for key in ["E", "B", "T", "remote_bytes"]))


if __name__ == "__main__":
    main()
