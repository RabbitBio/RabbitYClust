#!/usr/bin/env python3
"""Summarize NC-E P16.3 runs in RUNS/{n1,n2,n4,n8} using n1 as the sole baseline.

total_s is program wall time. core_s is LSH plus final clustering. Sketch and
the LSH breakdown are nested timers. ranks.csv sums each rank's ten waves.
u_enter_excess_s subtracts the fastest first reduction in each wave, a proxy
for arrival skew that also includes network variability. File parity is
verified separately with tools/p15/verify_shards.py.
"""

import argparse
import csv
from math import fsum, isfinite
from pathlib import Path
import re
import shlex
from statistics import mean


ROUND_STAGES = ("prepare_s", "sort_s", "buckets_s", "validate_cc_s")
STAGES = ("ingest_s", "sketch_s", "sort_route_s", "pull_filter_s", "banded_sw_s",
          "lsh_s", "final_s", "core_s", "write_s", "total_s") + ROUND_STAGES
COUNTERS = "rows reps records bytes request_bytes metadata_bytes miss_bytes windows dp_tasks".split()
TIMERS = ("partition_s partition_mpi_s collect_s plan_s fetch_s first_s overlap_s compute_s dp_s "
          "ready_s first_commit_s second_commit_s u_enter_s d_enter_s cc_enter_s cc_s gather_s filter_s").split()


def fields(line):
    return dict(token.split("=", 1) for token in line.split())


def algorithm(folder):
    cmd = shlex.split((folder / "command.txt").read_text())
    args = cmd[cmd.index("easy-cluster") + 1:]
    flags = {"--mpi-sequence-packed", "--mpi-local-cc", "--mpi-parallel-buckets",
             "--mpi-bucket-overlap", "--mpi-bucket-profile", "--mpi-bucket-rotate",
             "--mpi-bucket-sync-profile", "--mpi-bucket-prune", "--mpi-basin-parallel-scan",
             "--sharded-output"}
    if not flags.issubset(args):
        raise ValueError(f"{folder}: missing {sorted(flags.difference(args))}")
    for option, value in (("-s", 0.90), ("--cov", 0.80), ("--cov-mode", 0), ("--cluster-mode", 0),
                          ("-t", 24), ("--mpi-bucket-window-batches", 1), ("--mpi-cache-mib", 1024)):
        if args.count(option) != 1 or float(args[args.index(option) + 1]) != value:
            raise ValueError(f"{folder}: unexpected {option}")
    # Per-run output paths differ. Preserve the input path and all other options.
    for option in ("-o", "--rep-fasta", "--tmp-dir"):
        args[args.index(option) + 1] = ""
    return args


def diagnostics(folder, log, summary, rounds):
    nranks = summary["ranks"]
    remote = summary["on_demand"]
    samples = {}
    for line in re.findall(r"^\[P16 sync\] (.+)", log, re.M):
        data = fields(line)
        i, rank = int(data["round"]), int(data["rank"])
        x = {k: int(data[k]) for k in COUNTERS}
        x.update((k, float(data[k])) for k in TIMERS)
        if ((i, rank) in samples or (int(data["step"]), int(data["part"]), int(data["wave"])) != (i, 0, 0)
                or not all(isfinite(v) and v >= 0 for v in x.values()) or x["reps"] > x["rows"]
                or x["overlap_s"] > x["fetch_s"] + 1e-8):
            raise ValueError(f"{folder}: inconsistent trace for round {i}, rank {rank}")
        samples[i, rank] = x
    if set(samples) != {(i, r) for i in range(10) for r in range(nranks)}:
        raise ValueError(f"{folder}: expected one sample for every round and rank")
    round_rows = []
    timings = [fields(line) for line in re.findall(r"^\[LSH timing\] (.+)", log, re.M)]
    if len(timings) != len(rounds):
        raise ValueError(f"{folder}: incomplete round timers")
    for (i, counters), timing in zip(rounds, timings):
        wave = [samples[int(i), r] for r in range(nranks)]
        if sum(x["dp_tasks"] for x in wave) != int(re.search(r"\bdp=(\d+)", counters)[1]):
            raise ValueError(f"{folder}: DP counts differ in round {i}")
        fastest = min(x["u_enter_s"] for x in wave)
        for x in wave:
            x["u_enter_excess_s"] = x["u_enter_s"] - fastest
        durations = {k: float(timing[k]) for k in ROUND_STAGES}
        if (timing["round"] != i or int(timing["parts"]) != 1
                or abs(fsum(durations.values()) - float(timing["total_s"])) > 1e-6):
            raise ValueError(f"{folder}: inconsistent timers in round {i}")
        # The last rank to reach the first commit can change at each round.
        slow = max(range(nranks), key=lambda r: wave[r]["ready_s"])
        detail = dict(nodes=summary["nodes"], round=int(i), **durations)
        detail["slow_rank"] = slow
        for k in ("ready_s", "dp_s"):
            detail["slow_minus_mean_" + k] = wave[slow][k] - mean(x[k] for x in wave)
        detail["mean_u_enter_excess_s"] = mean(x["u_enter_excess_s"] for x in wave)
        round_rows.append(detail)
    for key in ROUND_STAGES + ("slow_minus_mean_ready_s", "slow_minus_mean_dp_s"):
        summary[key] = fsum(x[key] for x in round_rows)

    rows = []
    for rank in range(nranks):
        waves = [samples[i, rank] for i in range(10)]
        row = dict(nodes=summary["nodes"], rank=rank)
        row.update((k, sum(x[k] for x in waves)) for k in COUNTERS)
        row.update((k, fsum(x[k] for x in waves)) for k in TIMERS + ["u_enter_excess_s"])
        row["exposed_s"] = row["fetch_s"] - row["overlap_s"]
        if not remote:
            # Shared-memory ranks have DP timers but no remote-window compute profiler.
            row["compute_s"] = None
        rows.append(row)
    profiles = [fields(line) for line in re.findall(r"^\[MPI bucket profile\] (.+)", log, re.M)]
    profiles.sort(key=lambda p: int(p["rank"]))
    if len(profiles) != nranks or any(
            (int(p["rank"]), int(p["enabled"]), int(p["windows"])) != (r, remote, rows[r]["windows"])
            for r, p in enumerate(profiles)):
        raise ValueError(f"{folder}: inconsistent bucket profiles")
    for key in ("ready_s", "dp_s", "fetch_s", "exposed_s", "u_enter_s", "u_enter_excess_s", "cc_s"):
        summary["mean_" + key] = mean(row[key] for row in rows)
        summary["max_" + key] = max(row[key] for row in rows)
    summary["rank0_u_enter_excess_s"] = rows[0]["u_enter_excess_s"]
    totals = {k: sum(row[k] for row in rows) for k in COUNTERS}
    summary["bucket_records"] = totals["records"]
    summary["bucket_bytes"] = totals["bytes"]
    # Fallback miss_bytes already contains fallback metadata.
    summary["bucket_traffic_bytes"] = sum(totals[k] for k in ("bytes", "request_bytes", "metadata_bytes", "miss_bytes"))
    fetch = fsum(row["fetch_s"] for row in rows)
    summary["overlap_pct"] = 100 * fsum(row["overlap_s"] for row in rows) / fetch if fetch else None
    if remote:
        traffic = fields(re.search(r"\[P13\] RMA (.+)", log)[1])
        if not fetch or any(int(traffic[k]) != summary[k] for k in ("bucket_records", "bucket_bytes")):
            raise ValueError(f"{folder}: P13 traffic or fetch mismatch")
    elif fetch or totals["windows"] or totals["records"] or summary["bucket_traffic_bytes"]:
        raise ValueError(f"{folder}: unexpected remote fetch on one node")
    return rows, round_rows


def read(folder, nodes):
    log = (folder / "run.log").read_text(errors="replace")
    nranks = 2 * nodes

    def one(pattern):
        matches = re.findall(pattern, log)
        if len(matches) != 1:
            raise ValueError(f"{folder}: expected one match for {pattern}")
        return matches[0]

    one(rf"MPI Summary \({nranks} ranks x 24 threads\)")
    opts = fields(one(r"\[MPI\] Bucket options: (.+)"))
    remote = int(nodes > 1)
    if tuple(int(opts[k]) for k in ("parallel", "on_demand", "window_batches", "rotate", "prune", "sync")) != (
            1, remote, remote, 1, 1, 1):
        raise ValueError(f"{folder}: unexpected bucket settings")
    one(r"thread_multiple=1 transport=packed service_threads=1" if remote else r"sequence RMA bypassed")
    rounds = re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", log)
    if ([int(i) for i, _ in rounds] != list(range(10)) or not rounds[-1][1].endswith("components=55926661")
            or one(r"Total Clusters\s*:\s*(\d+)") != "56924601"
            or one(r"Total Sequences\s*:\s*(\d+)") != "100000000"):
        raise ValueError(f"{folder}: unexpected rounds or output counts")
    row = dict(run=folder.name, nodes=nodes, ranks=nranks, threads=24, on_demand=remote)
    row["ingest_s"] = float(one(rf"Ingested 100000000 sequences \(35989776510 aa\) across {nranks} MPI ranks "
                                rf"on {nodes} SMP node\(s\) .*? in ([\d.]+) s"))
    for key, label in (("sketch_s", "SIMD Sketch"), ("lsh_s", "LSH Grouping"), ("final_s", "Final Cluster"),
                       ("write_s", "POSIX Write"), ("total_s", "Total Wall")):
        row[key] = float(one(label + r" Time\s*:\s*([\d.]+) s"))
    for key, label in (("sort_route_s", "Sort/Route"), ("pull_filter_s", "Pull/Filter"), ("banded_sw_s", "BandedSW")):
        row[key] = float(one(label + r"=([\d.]+)s"))
    row["core_s"] = row["lsh_s"] + row["final_s"]
    row["other_s"] = row["total_s"] - row["core_s"] - row["write_s"] - row["ingest_s"]
    ranks, details = diagnostics(folder, log, row, rounds)
    if any(row[k] <= 0 for k in STAGES):
        raise ValueError(f"{folder}: nonpositive elapsed time")
    for stage, key, count in (("Commit", "commit", 49495187), ("LocalDP", "local_dp", 426322229),
                              ("BasinCompute", "basin_compute", 104629250)):
        stats = fields(one(r"\[MPI metrics\] stage=" + stage + r" (.+)"))
        if int(stats["work"]) != count:
            raise ValueError(f"{folder}: unexpected {stage} work")
        row[key + "_max_s"] = float(stats["max_s"])
        row[key + "_median_s"] = float(stats["median_s"])
    rss = one(r"peak_rss_kib_by_rank=([0-9,]+)").split(",")
    if len(rss) != nranks:
        raise ValueError(f"{folder}: incomplete rank RSS")
    row["max_rank_rss_mib"] = max(map(int, rss)) / 1024
    return row, ranks, details, (algorithm(folder), rounds)


def save(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 9) if isinstance(v, float) else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs
    summaries, ranks, waves, strong = [], [], [], []
    for nodes in (1, 2, 4, 8):
        row, details, rounds, settings = read(runs / f"n{nodes}", nodes)
        if nodes == 1:
            reference = settings
        elif settings != reference:
            parser.error(f"n{nodes}: algorithm options or round counters differ from n1")
        summaries.append(row)
        ranks.extend(details)
        waves.extend(rounds)
    for metric in STAGES:
        baseline = summaries[0][metric]
        for row in summaries:
            nodes, elapsed = row["nodes"], row[metric]
            speedup = baseline / elapsed
            strong.append(dict(metric=metric, nodes=nodes, elapsed_s=elapsed, speedup_vs_1=speedup,
                               efficiency_vs_1_pct=100 * speedup / nodes, excess_vs_ideal_s=elapsed - baseline / nodes))
    save(runs / "summary.csv", summaries)
    save(runs / "strong.csv", strong)
    save(runs / "ranks.csv", ranks)
    save(runs / "rounds.csv", waves)


if __name__ == "__main__":
    main()
