#!/usr/bin/env python3
"""Compare the NC-E 100M base and prune runs (8 nodes, 2 x 24 each).

stages.csv summarizes rank totals. The two excess columns instead subtract
the fastest rank in *each wave* before summing. For the entry reductions
this estimates arrival skew, including network variability. MPI durations
include transport and waiting. Nested timers must not be added together.
rounds.csv reports spreads of local durations, not synchronized timestamps.
Use tools/p15/verify_shards.py separately for complete output parity.
"""

import argparse
import csv
from math import fsum, isfinite
from pathlib import Path
import re
from statistics import mean, median

from compare import read


RANKS = range(16)
ROUNDS = range(10)
COUNTS = "rows reps records bytes request_bytes metadata_bytes miss_bytes dp_tasks windows".split()
TIMERS = ("partition_s partition_mpi_s collect_s plan_s fetch_s first_s overlap_s "
          "compute_s dp_s ready_s first_commit_s second_commit_s cc_s gather_s filter_s").split()
for prefix in ("u_", "d_"):
    TIMERS += [prefix + k for k in ("enter_s", "dedup_s", "count_s", "budget_s", "connect_s",
                                    "retain_s", "budget_mpi_s", "connect_mpi_s", "retain_mpi_s")]
TIMERS += "cc_enter_s cc_local_s cc_global_s cc_publish_s cc_local_mpi_s cc_global_mpi_s cc_publish_mpi_s".split()


def placement(folder):
    if (folder / "rank-0.txt").exists():
        rows = [dict(field.split("=", 1) for field in (folder / f"rank-{r}.txt").read_text().split())
                for r in RANKS]
    else:
        with (folder / "placement.csv").open() as f:
            rows = list(csv.DictReader(f))
    hosts = [row["host"] for row in rows]
    if len(rows) != 16 or hosts[::2] != hosts[1::2] or len(set(hosts)) != 8:
        raise ValueError(f"{folder}: expected two ranks on each of eight hosts")
    layout = []
    for i, row in enumerate(rows):
        if tuple(int(row[k]) for k in ("rank", "local", "threads")) != (i, i % 2, 24):
            raise ValueError(f"{folder}: unexpected rank assignment for {i}")
        layout.append((row["host"], row["cpus"]))
    return layout


def parse(folder):
    summary, rounds, (windows, records, payload) = read(folder, 1, True)
    log = (folder / "run.log").read_text(errors="replace")
    prune = folder.name == "prune"
    if not re.search(rf"\[MPI\] Bucket options: .*rotate=1 prune={int(prune)} sync=1\b", log):
        raise ValueError(f"{folder}: unexpected profiling or pruning options")
    samples = {}
    for line in re.findall(r"^\[P16 sync\] (.+)", log, re.M):
        fields = dict(token.split("=", 1) for token in line.split())
        key = int(fields["round"]), int(fields["rank"])
        values = {k: int(fields[k]) for k in COUNTS + ["step", "part", "wave"]}
        values.update((k, float(fields[k])) for k in TIMERS)
        if key in samples or not all(isfinite(v) and v >= 0 for v in values.values()):
            raise ValueError(f"{folder}: duplicate or invalid sample {key}")
        if values["reps"] > values["rows"] or (not prune and values["reps"] != values["rows"]):
            raise ValueError(f"{folder}: invalid request plan {key}")
        # Miss bytes include fallback metadata. Count them only once.
        values["traffic_bytes"] = sum(values[k] for k in ("bytes", "request_bytes", "metadata_bytes", "miss_bytes"))
        values["exposed_s"] = values["fetch_s"] - values["overlap_s"]
        values["window_s"] = values["plan_s"] + values["compute_s"] + values["exposed_s"]
        values["non_dp_s"] = values["compute_s"] - values["dp_s"]
        values["other_ready_s"] = values["ready_s"] - values["window_s"] - values["collect_s"]
        if min(values[k] for k in ("exposed_s", "non_dp_s", "other_ready_s")) < -1e-6:
            raise ValueError(f"{folder}: overlapping phase breakdown in sample {key}")
        samples[key] = values
    if set(samples) != {(i, r) for i in ROUNDS for r in RANKS}:
        raise ValueError(f"{folder}: expected ten waves with 16 rank samples each")
    for i in ROUNDS:
        wave = [samples[i, r] for r in RANKS]
        if len({(x["step"], x["part"], x["wave"]) for x in wave}) != 1:
            raise ValueError(f"{folder}: inconsistent wave ID in round {i}")
        if sum(x["dp_tasks"] for x in wave) != int(re.search(r"\bdp=(\d+)", rounds[i][1])[1]):
            raise ValueError(f"{folder}: DP task mismatch in round {i}")
    if windows != [sum(samples[i, r]["windows"] for i in ROUNDS) for r in RANKS]:
        raise ValueError(f"{folder}: window totals differ from MPI bucket profile")
    totals = {k: sum(x[k] for x in samples.values()) for k in COUNTS + ["traffic_bytes"]}
    if (totals["records"], totals["bytes"]) != (records, payload):
        raise ValueError(f"{folder}: sequence totals differ from P13 bucket records or bytes")
    summary.update(totals)
    # The P16.1/2 reader predates serialized preflight. Include its cost
    # when reporting complete window times for both versions.
    spans = [sum(samples[i, r]["window_s"] for i in ROUNDS) for r in RANKS]
    summary.update(slow_rank=spans.index(max(spans)), window_max_s=max(spans),
                   window_median_s=median(spans), window_max_minus_median_s=max(spans) - median(spans),
                   window_max_minus_rank0_s=max(spans) - spans[0])
    transport = dict(re.findall(r"(\w+)=(\d+)", re.search(r"\[P13\] RMA (.*)", log)[1]))
    summary["all_sequence_bytes"] = sum(int(transport[k]) for k in (
        "packed_bytes", "request_bytes", "metadata_bytes", "miss_bytes", "miss_metadata_bytes"))
    for stage in ("Partition", "Filter", "Commit"):
        summary[stage.lower() + "_sent_bytes"] = int(re.search(
            rf"\[MPI metrics\] stage={stage} .*?\bsent_bytes=(\d+)", log)[1])
    summary["pruned_rows_pct"] = 100 * (1 - totals["reps"] / totals["rows"])
    return summary, rounds, samples


def statistics(run, samples):
    stages, rounds = [], []
    for i in ROUNDS:
        row = dict(run=run, round=i)
        for key in COUNTS + ["traffic_bytes"]:
            row[key] = sum(samples[i, r][key] for r in RANKS)
        rounds.append(row)
    for key in COUNTS + ["traffic_bytes"] + TIMERS + ["exposed_s", "window_s", "non_dp_s", "other_ready_s"]:
        waves = [[samples[i, r][key] for r in RANKS] for i in ROUNDS]
        totals = list(map(sum, zip(*waves)))
        stages.append(dict(run=run, metric=key, rank0=totals[0], min=min(totals), mean=mean(totals),
                           max=max(totals), max_rank=totals.index(max(totals)),
                           sum_wave_mean_minus_min=fsum(mean(w) - min(w) for w in waves),
                           sum_wave_rank0_minus_min=fsum(w[0] - min(w) for w in waves)))
        for row, w in zip(rounds, waves):
            if key in ("ready_s", "dp_tasks", "dp_s", "fetch_s", "compute_s"):
                row[f"rank0_{key}"] = w[0]
                row[f"mean_{key}"] = mean(w)
                row[f"min_{key}"] = min(w)
                row[f"max_{key}"] = max(w)
                row[f"max_rank_{key}"] = w.index(max(w))
            if key == "ready_s":
                row["ready_spread_s"] = max(w) - min(w)
            if key in ("u_enter_s", "d_enter_s", "cc_enter_s", "u_count_s", "d_count_s"):
                row[f"mean_excess_{key}"] = mean(w) - min(w)
                row[f"rank0_excess_{key}"] = w[0] - min(w)
    # Use the same rank throughout a wave. Adding independent phase
    # maxima would ascribe work to the critical rank that it did not do.
    for i, row in enumerate(rounds):
        slow = samples[i, row["max_rank_ready_s"]]
        for k in ("ready_s", "collect_s", "plan_s", "exposed_s", "non_dp_s", "dp_s", "other_ready_s"):
            row["slow_minus_mean_" + k] = slow[k] - mean(samples[i, r][k] for r in RANKS)
        row["slow_dp_tasks"] = slow["dp_tasks"]
        row["slow_u_enter_s"] = slow["u_enter_s"]
    return stages, rounds


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 9) if isinstance(v, float) else v for k, v in row.items()})


def rank_details(run, samples, rounds):
    # Normalize within each round to separate work imbalance from the
    # difference between the large first round and later rounds.
    for i, wave in enumerate(rounds):
        for r in RANKS:
            x = samples[i, r]
            row = dict(run=run, round=i, rank=r, slowest=int(r == wave["max_rank_ready_s"]))
            for metric in ("dp_tasks", "dp_s", "ready_s"):
                row[metric] = x[metric]
                row[metric + "_relative"] = x[metric] / wave["mean_" + metric]
            for metric in ("bytes", "traffic_bytes", "plan_s", "exposed_s", "non_dp_s", "u_enter_s"):
                row[metric] = x[metric]
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs
    summaries, stages, rounds, ranks = [], [], [], []
    for run in ("base", "prune"):
        folder = runs / run
        summary, counters, samples = parse(folder)
        layout = placement(folder)
        if run == "base":
            baseline, reference, original = layout, counters, samples
        else:
            if layout != baseline or counters != reference:
                parser.error("rank placements or round counters differ from base")
            for key, sample in samples.items():
                for field in ("step", "part", "wave", "rows", "windows", "dp_tasks"):
                    if sample[field] != original[key][field]:
                        parser.error(f"{field} differs in (round, rank) {key}")
        summaries.append(summary)
        per_stage, per_round = statistics(run, samples)
        stages.extend(per_stage)
        rounds.extend(per_round)
        ranks.extend(rank_details(run, samples, per_round))
    save(runs / "summary.csv", summaries)
    save(runs / "stages.csv", stages)
    save(runs / "rounds.csv", rounds)
    save(runs / "rank_rounds.csv", ranks)


if __name__ == "__main__":
    main()
