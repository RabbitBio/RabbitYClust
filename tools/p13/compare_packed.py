#!/usr/bin/env python3
"""Compare single-pass omp36.log, rma.log and packed.log in a directory. Write CSV to stdout."""

import argparse
import csv
import re
import sys
from pathlib import Path


def read(path):
    text = path.read_text(errors="replace")
    rounds = re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", text)
    if not rounds or any(int(index) != i for i, (index, _) in enumerate(rounds)):
        raise ValueError(f"{path}: expected a single pass with consecutive rounds")

    def elapsed(label):
        seconds, = re.findall(label + r"\s*:\s*([\d.]+) s", text)
        return seconds

    row = dict(run=path.stem, rounds=len(rounds), total_s=elapsed("Total Wall Time"),
               lsh_s=elapsed("LSH Grouping Time"), final_s=elapsed("Final Cluster Time"))
    if path.stem == "omp36":
        return rounds, row

    def records(prefix):
        return [dict(re.findall(r"(\w+)=([\d.]+)", line))
                for line in re.findall(re.escape(prefix) + r" (.+)", text)]

    summary, = records("[P13] RMA")
    if (path.stem == "packed") != (int(summary.get("packed_requests", 0)) > 0):
        raise ValueError(f"{path}: unexpected batch transport")
    for key in ("bucket_records", "bucket_bytes", "skipped", "records", "packed_bytes",
                "miss_length", "miss_decode", "peak_cache_bytes", "batch_gets", "metadata_bytes"):
        row[key] = int(summary[key])
    for key in ("packed_requests", "length_requests", "request_bytes"):
        row[key] = int(summary.get(key, 0))
    for stage in ("BasinPrepare", "BasinCompute"):
        metric, = records(f"[MPI metrics] stage={stage}")
        row[stage + "_max_s"] = metric["max_s"]
    ranks = records("[MPI bucket profile]")
    if sorted(int(r["rank"]) for r in ranks) != [0, 1] or any(r["enabled"] != "1" for r in ranks):
        raise ValueError(f"{path}: expected two ranks with bucket overlap enabled")
    for r in ranks:
        fetch, overlap, exposed = (float(r[k]) for k in ("fetch_s", "overlap_s", "exposed_s"))
        if not 0 <= overlap <= fetch or abs(fetch - overlap - exposed) > 2e-6:
            raise ValueError(f"{path}: inconsistent bucket timings on rank {r['rank']}")

    # Sum rank-local intervals before dividing. Fetch includes preparing the requests
    # and constructing the cache. Bytes count only compressed bucket payloads.
    totals = {key: sum(float(r[key]) for r in ranks)
              for key in ("fetch_s", "compute_s", "overlap_s", "exposed_s", "first_s")}
    if totals["fetch_s"] <= 0 or row["bucket_bytes"] <= 0:
        raise ValueError(f"{path}: no remote bucket transfer")
    row.update({"mean_" + key: f"{value / len(ranks):.6f}" for key, value in totals.items()})
    row["payload_MB_s_per_rank"] = f"{row['bucket_bytes'] / totals['fetch_s'] / 1e6:.3f}"
    row["overlap_pct"] = f"{100 * totals['overlap_s'] / totals['fetch_s']:.3f}"
    return rounds, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    (reference, omp), (baseline, rma), (actual, packed) = (
        read(args.directory / name) for name in ("omp36.log", "rma.log", "packed.log"))
    if not reference == baseline == actual:
        parser.error("round counters differ between runs")
    for key in ("bucket_records", "bucket_bytes", "records", "packed_bytes", "skipped"):
        if rma[key] != packed[key]:
            parser.error(f"{key} differs between MPI runs ({rma[key]} vs {packed[key]})")
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rma), lineterminator="\n")
    writer.writeheader()
    writer.writerows([omp, rma, packed])


if __name__ == "__main__":
    main()
