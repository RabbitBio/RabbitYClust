"""Collate completed A5000 runs. Never treats a missing pair as a successful check."""
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
from statistics import mean


def write(name, rows):
    if not rows:
        return
    output = Path("report") / (name + ".csv")
    part = output.with_suffix(".tmp")
    with part.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    part.replace(output)


def fraction(n, d):
    return round(n / d, 5) if d else ""


def load():
    data, passes = [], []
    for run in sorted(Path("runs").glob("*/run.json")):
        r = json.loads(run.read_text())
        score_path = run.with_name("metrics.json")
        if score_path.exists():
            metrics = json.loads(score_path.read_text())
            assert metrics["tsv_sha256"] == r["sha256"] and metrics["clusters"] == r["clusters"]
            r.update({k: v for k, v in metrics.items() if k != "command"})
        log = run.with_name("cluster.log").read_text()
        rounds = []
        for section in log.split("[UF]")[:-1]:
            ids = re.findall(r"\[Round\s+(\d+)\]", section)
            if not ids:
                continue
            dp = sum(map(int, re.findall(r", dp=(\d+)", section)))
            timings = re.findall(r"-> components=(\d+) \(([\d.]+) ms\)", section)
            assert len(ids) == len(timings), r["name"]
            rounds.append(int(ids[-1]) + 1)
            passes.append(dict(run=r["name"], stage=len(rounds), rounds=rounds[-1],
                               batches=len(ids), lsh_dp=dp, components=int(timings[-1][0]),
                               batch_wall_s=round(sum(float(t) for _, t in timings) / 1000, 4)))
        assert r["rounds"] == sum(rounds), r["name"]
        r["variant"] = {"1": "A", "all": "B-All"}.get(r["batch"], "B" + r["batch"])
        r["pass_rounds"] = "/".join(map(str, rounds))
        data.append(r)
    assert len({r["binary"] for r in data}) <= 1, "Mixed binaries"
    data.sort(key=lambda r: (r["n"], -r["s"], ("1","2","4","8","all").index(r["batch"]),
                             r["threads"], r["workers"]))
    return data, passes


def main():
    Path("report").mkdir(exist_ok=True)
    rows, passes = load()
    write("passes", passes)
    index = {(r["n"], r["s"], r["batch"], r["threads"], r["workers"]): r for r in rows}
    metrics = ("purity_pct", "pairwise_pct", "macro_pct", "band_pct")
    audit_fields = ("s","variant","threads","workers","clusters", *metrics, "band_label",
                    "passed","assigned","violations","hits","pairs","queries","valid","band_hits",
                    "band_total","max_basin","final_basin","dp_lsh","dp_greedy","dp_cells","dp_estimate",
                    "pass_rounds","batches","wall_s","group_s","final_s","rss_kib","sha256")
    perf_fields = ("n","s","variant","threads","workers","wall_s","group_s","final_s",
                   "sketch_s","write_s","elapsed_s","user_s","system_s","rss_kib","clusters",
                   "max_basin","final_basin","dp_lsh","dp_greedy","pass_rounds","batches","sha256")
    grouped = defaultdict(list)
    audited, timings, comparisons, consistency = [], [], [], []
    for r in rows:
        n, s, b, t, w = (r[key] for key in ("n","s","batch","threads","workers"))
        base = index.get((n,s,"1",t,1))
        serial = index.get((n,s,b,t,1))
        grouped[n,s,r["variant"]].append(r)
        if "purity_pct" in r:
            a = {k:r[k] for k in audit_fields}
            if "purity_pct" not in base:
                raise ValueError("Audit A first")
            for k in metrics:
                a[k.replace("_pct", "_delta_pp")] = round(r[k] - base[k], 6)
            a["dp_cells_vs_A"] = fraction(r["dp_cells"], base["dp_cells"])
            audited.append(a)
        point = {k:r[k] for k in perf_fields}
        timings.append(point)
        if n == 1 or (w == 1 and b != "1"):
            continue
        ref = index.get((n,s,b,9,w))
        one = index.get((n,s,b,36,w))
        comp = {k:r[k] for k in ("n","s","variant","threads","workers","wall_s","group_s",
                                   "final_s","dp_lsh","max_basin","batches","pass_rounds")}
        for stage in ("wall", "group", "final"):
            k = stage + "_s"
            for label, row in [("9t",ref), ("36t",one), ("A",base),
                               ("w1",serial if b != "1" else None)]:
                comp[f"{stage}_speedup_vs_{label}"] = fraction(row[k],r[k]) if row else ""
        comp["parallel_efficiency_9t_pct"] = fraction(100 * ref["wall_s"] * 9, r["wall_s"] * t) if ref else ""
        comp["w1_identical"] = int(serial["sha256"] == r["sha256"]) if serial and b!="1" else ""
        comparisons.append(comp)
    for (n,s,b), group in grouped.items():
        shas = {r["sha256"] for r in group}
        consistency.append(dict(n=n,s=s,variant=b,runs=len(group),distinct_tsv=len(shas),
                                distinct_clusters=len({r["clusters"] for r in group}),
                                distinct_lsh_dp=len({r["dp_lsh"] for r in group}),
                                status="different" if len(shas)>1 else ("match" if len(group)>1 else "single"),
                                configurations=" ".join(f'{r["threads"]}t/{r["workers"]}w' for r in group)))
    write("accuracy", audited)
    write("timings", timings)
    write("scaling", comparisons)
    write("consistency", consistency)
    print(len(rows), "clusterings,", len(audited), "full audits,", len(comparisons), "scaling points")
    print("Mismatches:", [(g["n"],g["s"],g["variant"]) for g in consistency if g["status"] == "different"])
    for b in ("B2","B4","B8","B-All"):
        sample = [a for a in audited if a["variant"]==b]
        if not sample:
            continue
        print(b, len(sample), "mean delta pp", *(round(mean(a[k+"_delta_pp"] for a in sample), 4)
                for k in ("purity","pairwise","macro","band")),
              "mean cell ratio", round(mean(a["dp_cells_vs_A"] for a in sample), 3))


if __name__ == "__main__":
    main()
