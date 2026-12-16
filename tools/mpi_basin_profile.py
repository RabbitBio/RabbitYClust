#!/usr/bin/env python3
"""Summarize complete --mpi-basin-profile logs by cascade pass."""

import argparse
import csv
from pathlib import Path
import re
import statistics
import sys

METRICS = (
    "members", "residues", "dp", "estimated_cells", "executed_cells",
    "simd_issued", "simd_util", "scalar_cells", "dp_cpu_s", "non_dp_cpu_s",
    "cpu_cores", "giant_s", "medium_s", "micro_s", "compute_s",
)


def passes(path):
    """Keep each pass separate. An incomplete set of ranks would bias the ratios."""
    groups = []
    current = []
    size = None
    with path.open(errors="replace") as log:
        for line in log:
            if "[MPI basin] " in line:
                fields = line.split("[MPI basin] ", 1)[1]
                row = dict(token.split("=", 1) for token in fields.split())
                rank = int(row["rank"])
                if rank == 0 and current:
                    groups.append(current)
                    current = []
                if rank != len(current) or (current and row["weight"] != current[0]["weight"]):
                    raise ValueError("unexpected rank order or inconsistent scheduling weight")
                wall = float(row["compute_s"])
                row["cpu_cores"] = float(row["cpu_s"]) / wall if wall else 0
                current.append(row)
            elif "MPI Summary" in line:
                match = re.search(r"MPI Summary \((\d+) ranks", line)
                if match:
                    if size is not None:
                        raise ValueError("use one input file per run")
                    size = int(match[1])
    if current:
        groups.append(current)
    if not groups:
        raise ValueError("no per-rank data, enable --mpi-basin-profile")
    if not size or any(len(group) != size for group in groups):
        raise ValueError("missing rank data or final MPI summary")
    return groups


def summarize(group):
    slow = max(range(len(group)), key=lambda r: float(group[r]["compute_s"]))
    for name in METRICS:
        values = [float(row[name]) for row in group]
        avg, peak = statistics.mean(values), max(values)
        yield (name, avg, statistics.median(values), peak, peak / avg if avg else 0,
               values.index(peak), values[slow], slow)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", type=Path, nargs="+")
    parser.add_argument("--csv", action="store_true", help="write comma-separated rows")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    headings = ("metric", "mean", "median", "max", "max_mean", "max_rank", "slow_value", "slow_rank")
    if args.csv:
        writer.writerow(("log", "pass", "weight", "ranks") + headings)
    else:
        print("slow_rank is the rank with the largest compute_s. slow_value is that rank's metric.")
    for path in args.logs:
        try:
            for i, group in enumerate(passes(path), 1):
                info = (str(path), i, group[0]["weight"], len(group))
                if not args.csv:
                    print("\n{}  pass {}  {}  {} ranks".format(*info))
                    print("{:16} {:>12} {:>12} {:>12} {:>9} {:>9} {:>12} {:>10}".format(*headings))
                for result in summarize(group):
                    if args.csv:
                        writer.writerow(info + result)
                    else:
                        print("{:16} {:12.6g} {:12.6g} {:12.6g} {:9.4f} {:9} {:12.6g} {:10}".format(*result))
        except (OSError, ValueError, KeyError) as exc:
            parser.error(f"{path}: {exc}")


if __name__ == "__main__":
    main()
