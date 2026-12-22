"""Run A5000 OpenMP experiments serially from a directory containing build/yclust.

Each run uses a single process with the original 128 GiB OpenMP planning budget.
MPI runs use resident shards and reject --memory-limit.
"""
import argparse
import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

from audit import FASTA, digest

ROOT = Path.cwd()
EXE = ROOT / "build/yclust"
AUDIT = Path(__file__).resolve().with_name("audit.py")
RESULTS = ROOT / "runs"
FA = FASTA.parent
VARIANTS = ("1", "2", "4", "8", "all")


def note(*args):
    print(datetime.datetime.now().isoformat(timespec="seconds"), *args, flush=True)


def save(path, data):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(path)


def placement(threads):
    if threads not in (9, 18, 36, 72):
        raise ValueError("Expected 9/18/36/72 physical cores")
    # A5000: sibling IDs are 72..143. Keep small runs on socket zero.
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=str(threads),
               OMP_PLACES=",".join("{%d}" % i for i in range(threads)),
               OMP_PROC_BIND="spread,close", OMP_DYNAMIC="FALSE", OMP_MAX_ACTIVE_LEVELS="1",
               OMP_THREAD_LIMIT=str(threads), GOMP_SPINCOUNT="1000", LC_ALL="C")
    env.pop("YCLUST_OMP_DP_METRICS", None)
    numa = ["numactl", f"--physcpubind=0-{threads - 1}",
            "--membind=0" if threads <= 36 else "--interleave=0,1"]
    return env, numa


def prepare(n):
    src = FA / f"{n}m_nr.fa"
    if n == 1:
        return src
    db = ROOT / f"nr{n}.aastore"
    marker = ROOT / f"nr{n}.json"
    if not marker.exists():
        note("makedb", n)
        env, numa = placement(72)
        cmd = [*numa, str(EXE), "makedb", "-i", str(src), "-o", str(db), "-t", "72"]
        with (ROOT / f"nr{n}.log").open("w") as out:
            subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, check=True, env=env)
        save(marker, dict(input=str(src), sha256=digest(src), command=cmd))
    elif not db.is_dir():
        raise ValueError(f"Missing {db}")
    return db


def parse(log, n):
    def find(pattern, cast=float):
        return cast(re.search(pattern, log).group(1))
    if find(r"Total Sequences\s+: (\d+)", int) != n * 1000000:
        raise ValueError("Unexpected input size")
    passes = re.findall(r"\[FinalCluster\] Refining .*?max_basin=(\d+)", log)
    rounds = re.findall(r"\[Round\s+(\d+)\]", log)
    counts = [re.findall(r"\[Round\s+(\d+)\]", section) for section in log.split("[UF]")]
    result = dict(
        clusters=find(r"Total Clusters\s+: (\d+)", int),
        sketch_s=find(r"SIMD Sketch Time\s+: ([.\d]+)"),
        group_s=find(r"LSH Grouping Time\s+: ([.\d]+)"),
        final_s=find(r"Final Cluster Time\s+: ([.\d]+)"),
        write_s=find(r"Output Write Time\s+: ([.\d]+)"),
        wall_s=find(r"Total Wall Time\s+: ([.\d]+)"),
        dp_lsh=find(r"LSH_SW=(\d+)", int),
        dp_greedy=find(r"Greedy_SW=(\d+)", int),
        max_basin=max(map(int, passes)), final_basin=int(passes[-1]),
        batches=len(rounds), rounds=sum(int(seq[-1])+1 for seq in counts if seq),
    )
    cells = re.findall(r"\[LSH-DP\] estimated_cells=(\d+) simd_cells=(\d+) scalar_cells=(\d+)", log)
    if cells:
        result.update(dp_estimate=sum(int(x) for x, _, _ in cells),
                      dp_cells=sum(int(y)+int(z) for _, y, z in cells))
    return result


def run(n, s, batch, t, w, audit=False):
    if (ROOT / "STOP").exists():
        raise SystemExit("paused at run boundary")
    db = prepare(n)
    name = f"n{n}_s{s}_b{batch}_t{t}_w{w}"
    dest = RESULTS / name
    dest.mkdir(parents=True, exist_ok=True)
    info = dest / "run.json"
    tsv = dest / "out.tsv"
    if not info.exists():
        env, numa = placement(t)
        if n == 1:
            env["YCLUST_OMP_DP_METRICS"] = "1"
        cmd = [*numa, str(EXE), "easy-cluster", "-i", str(db), "-o", str(tsv),
               "--tmp-dir", str(dest / "tmp"), "-s", f"0.{s}", "--cov", "0.80", "--cov-mode", "0",
               "--cluster-mode", "0", "-t", str(t), "--no-progress", "--memory-limit", "128",
               "--lsh-round-batch", batch, "--lsh-round-workers", str(w)]
        note("start", name)
        start = time.monotonic()
        with (dest / "cluster.log").open("w") as out:
            subprocess.run(["/usr/bin/time", "-f", "%M %U %S", "-o", str(dest / "rss"), *cmd],
                           env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
        elapsed = time.monotonic() - start
        rss, user, system = (dest / "rss").read_text().split()
        log = (dest / "cluster.log").read_text()
        if batch != "1" and not re.search(rf"\[RoundBatch\] width=\d+ workers={w} ", log):
            raise ValueError("Round workers not activated")
        row = dict(name=name, n=n, s=s, batch=batch, threads=t, workers=w, elapsed_s=round(elapsed, 3),
                   rss_kib=int(rss), user_s=float(user), system_s=float(system), sha256=digest(tsv),
                   binary=digest(EXE), command=cmd, **parse(log, n))
        save(info, row)
        note("done", name, row["wall_s"], row["group_s"], row["clusters"], row["sha256"][:12])
    else:
        row = json.loads(info.read_text())
        if row["binary"] != digest(EXE):
            raise ValueError(f"Changed binary for {name}")
    if audit and not (dest / "metrics.json").exists():
        subprocess.run([sys.executable, str(AUDIT), "--tsv", str(tsv), "--threshold", str(s),
                        "--out", str(dest), "--threads", "12"], check=True)
        score = json.loads((dest / "metrics.json").read_text())
        if score["clusters"] != row["clusters"] or score["tsv_sha256"] != row["sha256"]:
            raise ValueError("Audit mismatch")
        note("scores", name, *(round(score[key + "_pct"], 4) for key in ("purity","pairwise","macro","band")))
    for ref in RESULTS.glob(f"n{n}_s{s}_b{batch}_*/run.json"):
        if json.loads(ref.read_text())["sha256"] != row["sha256"]:
            note("OUTPUT MISMATCH", name, ref.parent.name)
            (dest / "MISMATCH").touch()
    if n != 1 and not (dest / "MISMATCH").exists():
        tsv.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["accuracy", "check", "prepare", "scale", "serial"])
    parser.add_argument("--sizes", nargs="+", type=int, choices=[10,100], default=[10,100])
    parser.add_argument("--variants", nargs="+", choices=VARIANTS, default=VARIANTS)
    parser.add_argument("--threads", nargs="+", type=int, default=[36,72,18,9])
    parser.add_argument("--thresholds", nargs="+", type=int, default=None)
    args = parser.parse_args()
    lock = (ROOT / "experiment.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if args.phase == "prepare":
        for size in args.sizes:
            prepare(size)
        return
    if args.phase in ("accuracy", "check"):
        for s in args.thresholds or [90, 50, 70, 40]:
            for b in args.variants:
                if args.phase == "accuracy":
                    run(1, s, b, 36, 1 if b == "1" else min(4, int(b) if b != "all" else 4), True)
                elif b != "1":
                    run(1, s, b, 36, 1)
        return
    for n in args.sizes:
        for s in args.thresholds or [90]:
            for i, t in enumerate(args.threads):
                for b in args.variants[::1 if i % 2 == 0 else -1]:
                    w = 1 if args.phase == "serial" or b == "1" else (2 if b == "2" else 4)
                    run(n, s, b, t, w)


if __name__ == "__main__":
    main()
