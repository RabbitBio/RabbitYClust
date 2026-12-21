#!/usr/bin/env python3
"""Compare two single-pass runs with YCLUST_LSH_TIMING=1. Write CSV to stdout."""

import argparse
import csv
import re
import sys
from pathlib import Path


def read(path):
    text = path.read_text(errors="replace")
    rounds = re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+) \(([\d.]+) ms\)", text)
    timing = re.findall(r"\[LSH timing\] (.+)", text)
    if not timing or len(timing) != len(rounds):
        raise ValueError(f"{path}: expected one timing record per round")
    totals = dict.fromkeys(("prepare", "sort", "buckets", "validate_cc"), 0.0)
    for i, (line, (index, _, ms)) in enumerate(zip(timing, rounds)):
        row = dict(re.findall(r"(\w+)=([\d.]+)", line))
        if int(row["round"]) != i or int(index) != i:
            raise ValueError(f"{path}: expected one pass with consecutive rounds")
        seconds = {name: float(row[name + "_s"]) for name in totals}
        total = float(row["total_s"])
        if (abs(sum(seconds.values()) - total) > 5e-9 or min(seconds.values()) < 0
                or abs(total * 1000 - float(ms)) > 0.051):
            raise ValueError(f"{path}: inconsistent wall times in round {i}")
        for name, value in seconds.items():
            totals[name] += value

    def elapsed(label):
        value, = re.findall(label + r"\s*:\s*([\d.]+) s", text)
        return float(value)

    final = elapsed("Final Cluster Time")
    grouping = elapsed("LSH Grouping Time")
    if grouping + 0.001 < sum(totals.values()):
        raise ValueError(f"{path}: round time exceeds grouping time")
    post_sort = totals["buckets"] + totals["validate_cc"]
    totals.update(through_sort=totals["prepare"] + totals["sort"],
                  after_sort=post_sort, final=final,
                  after_sort_plus_final=post_sort + final,
                  validate_cc_plus_final=totals["validate_cc"] + final,
                  grouping=grouping, grouping_plus_final=grouping + final,
                  end_to_end=elapsed("Total Wall Time"))
    return [counters for _, counters, _ in rounds], totals


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("base", type=Path)
    ap.add_argument("scaled", type=Path)
    ap.add_argument("--cores", nargs=2, type=int, required=True)
    args = ap.parse_args()
    if min(args.cores) <= 0:
        ap.error("core counts must be positive")
    reference, base = read(args.base)
    actual, scaled = read(args.scaled)
    if reference != actual:
        ap.error("round counters differ")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("scope", "base_s", "scaled_s", "speedup", "efficiency_pct"))
    for name, seconds in base.items():
        other = scaled[name]
        ratio = seconds / other if other else None
        writer.writerow((name, f"{seconds:.6f}", f"{other:.6f}",
                         f"{ratio:.4f}" if ratio is not None else "",
                         f"{100 * ratio * args.cores[0] / args.cores[1]:.2f}" if ratio is not None else ""))


if __name__ == "__main__":
    main()
