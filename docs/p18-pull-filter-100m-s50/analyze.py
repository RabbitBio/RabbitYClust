"""Rebuild the NR100M s=0.50 tables from the archived per-rank wave log."""
import csv
import gzip
import math
import re
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
RANKS = 16
PASSES = [(7, 1), (18, 1), (48, 4)]  # (rounds, waves per round)
FIELDS = """pull_s pull_local_s pull_comm_s pull_wait_s pull_mpi_s
            fetch_s overlap_s fetch_mpi_s fetch_hidden_mpi_s
            select_s select_mpi_s select_wait_s cache_s cache_mpi_s cache_wait_s
            first_wait_s dp_s""".split()


def write(name, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.9f}" if isinstance(v, float) else v for k, v in row.items()})


def check(actual, expected, key, tol=1e-6):
    if not math.isclose(actual, expected, abs_tol=tol):
        raise ValueError((key, actual, expected))


def read(folder=HERE):
    waves = {}
    with gzip.open(folder / "sync.log.gz", "rt") as f:
        for line in f:
            row = {k: float(v) for k, v in re.findall(r"(\w+)=(\S+)", line)}
            waves.setdefault(int(row["step"]), []).append(row)
    passes = []
    step = 0
    for rounds, count in PASSES:
        group = []
        for rnd in range(rounds):
            for i in range(count):
                wave = sorted(waves[step], key=lambda x: x["rank"])
                if [x["rank"] for x in wave] != list(range(RANKS)):
                    raise ValueError(f"Incomplete rank set at step {step}")
                fastest = min(x["first_sync_s"] for x in wave)
                for x in wave:
                    key = (step, x["rank"])
                    if (x["round"], x["part"], x["wave"]) != (rnd, 0, i):
                        raise ValueError(key)
                    if not all(math.isfinite(v) and v >= 0 for v in x.values()):
                        raise ValueError(key)
                    check(x["sync_matched"], x["sync_calls"], key)
                    check(x["pull_s"], x["filter_s"] - x["dp_s"] - x["second_commit_s"], key)
                    check(x["pull_s"], x["pull_local_s"] + x["pull_mpi_s"], key)
                    check(x["pull_mpi_s"], x["pull_wait_s"] + x["pull_comm_s"], key)
                    check(x["first_wait_s"], x["first_sync_s"] - fastest, key)
                    for phase in ("select", "cache"):
                        if not x[phase+"_wait_s"] <= x[phase+"_mpi_s"] <= x[phase+"_s"]:
                            raise ValueError(key)
                    if not x["fetch_hidden_mpi_s"] <= x["fetch_mpi_s"] <= x["fetch_s"] + 1e-6:
                        raise ValueError(key)
                group.append(wave)
                step += 1
        passes.append(group)
    check(len(waves), step, "wave count")
    return passes


def breakdown(label, waves, rank=None):
    rows = [x for wave in waves for x in wave if rank is None or rank == x["rank"]]
    divisor = RANKS if rank is None else 1
    times = {k: math.fsum(x[k] for x in rows) / divisor for k in FIELDS}
    times["exposed_fetch_mpi_s"] = times["fetch_mpi_s"] - times["fetch_hidden_mpi_s"]
    shares = {k+"_pct": 100 * times["pull_"+k+"_s"] / times["pull_s"]
              for k in ("local", "comm", "wait")}
    return dict(cascade=label, rank="mean" if rank is None else rank,
                waves=len(waves), **times, **shares)


def skew(pass_id, step, wave):
    # Independent proxy for arrivals. Exclude selection, which already waits.
    pre = [x["ready_s"] - x["select_s"] for x in wave]
    late = pre.index(max(pre))
    dp = [x["dp_s"] for x in wave]
    wait = [x["first_wait_s"] for x in wave]
    return dict(cascade=pass_id, step=step, slowest_pre=late, slowest_dp=dp.index(max(dp)),
                min_first_wait=wait.index(min(wait)), mean_first_wait_s=mean(wait),
                pre_gap_s=max(pre)-mean(pre), dp_gap_at_late_s=dp[late]-mean(dp),
                tasks_at_late=int(wave[late]["dp_tasks"]), max_tasks=int(max(x["dp_tasks"] for x in wave)),
                mean_tasks=mean(x["dp_tasks"] for x in wave))


def main():
    passes = read()
    waves = [w for group in passes for w in group]
    totals = [breakdown(label, group, rank) for label, group in [("all", waves), *enumerate(passes, 1)]
              for rank in (0, None)]
    log = (HERE / "runs/n8/run.log").read_text()
    for row, scope in zip(totals[:2], ("rank0", "rank_mean")):
        line, = re.findall(r"\[MPI Pull/Filter\] scope=" + scope + r" (.*)", log)
        reported = dict(re.findall(r"(\w+)=(\S+)", line))
        for key, field in zip(FIELDS, ("pull_s", "local_s", "comm_s", "wait_est_s")):
            check(row[key], float(reported[field]), scope)
    write("breakdown.csv", totals)
    write("ranks.csv", [breakdown("all", waves, i) for i in range(RANKS)])
    by_step = []
    for i, group in enumerate(passes, 1):
        for wave in group:
            by_step.append(skew(i, len(by_step), wave))
    write("skew.csv", by_step)
    print("Short collectives", sum(w[0]["sync_matched"] for w in waves),
          "peak per wave", max(w[0]["sync_calls"] for w in waves))
    p3 = [s for s in by_step if s["cascade"] == 3]
    print("Pass 3 slowest pre ranks matching the slowest DP, most tasks, shortest first call",
          sum(s["slowest_pre"] == s["slowest_dp"] for s in p3),
          sum(s["tasks_at_late"] == s["max_tasks"] for s in p3),
          sum(s["slowest_pre"] == s["min_first_wait"] for s in p3))
    for key in ("mean_first_wait_s", "pre_gap_s", "dp_gap_at_late_s"):
        print("Pass 3", key, sum(row[key] for row in p3))
    for row in totals:
        print(row["cascade"], row["rank"], *(f"{k}={row[k]:.4f}" for k in FIELDS[:4]))


if __name__ == "__main__":
    main()
