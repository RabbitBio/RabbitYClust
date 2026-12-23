"""Compare unmodified easy-cluster TSV and representative FASTA bytes.

Run outside mpirun, e.g.
  python3 tests/test_mpi_parity.py --cpu build/yclust --mpi build_mpi/yclust \
      --mpirun-args='--oversubscribe --bind-to none'
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import subprocess
import sys
import tempfile


def fixture(path):
    """Interleave homologs, duplicate ties and truncations across input shards."""
    rng = random.Random(4251)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    records = []
    for family in range(20):
        length = 125 + family * 7
        ancestor = "".join(rng.choice(alphabet) for _ in range(length))
        variants = [ancestor, ancestor, ancestor[:length * 4 // 5],
                    ancestor[:length * 4 // 5 - 1], ancestor[:51] + "PKG" + ancestor[51:]]
        # One large family also exercises the capped pivot search in large buckets.
        for i in range(144 if family == 0 else 24):
            rate = (0.04, 0.09, 0.11, 0.28, 0.32, 0.48, 0.52, 0.59)[i % 8]
            seq = list(ancestor)
            for j in rng.sample(range(length), int(length * rate)):
                seq[j] = rng.choice(alphabet.replace(seq[j], ""))
            variants.append("".join(seq))
        for i, seq in enumerate(variants):
            records.append(">f{}_{} family {}\n{}\n{}\n".format(
                family, i, family, seq[:72], seq[72:]))
    rng.shuffle(records)
    path.write_text("".join(records))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    if not path.stat().st_size:
        raise RuntimeError("Empty output: {}".format(path))
    return h.hexdigest()


def check_sync_profile(text, ranks, log):
    """Reconcile rank-local pull times and the first collective in each wave."""
    tol = 5e-6
    timers = ("filter_s dp_s second_commit_s select_s cache_s pull_s pull_mpi_s pull_comm_s "
              "pull_wait_s pull_local_s fetch_mpi_s fetch_hidden_mpi_s select_mpi_s cache_mpi_s "
              "first_sync_s first_wait_s select_wait_s cache_wait_s").split()
    steps = {}
    for line in re.findall(r"\[P16 sync\] (.*)", text):
        row = dict(re.findall(r"(\w+)=(\S+)", line))
        try:
            step, rank = int(row["step"]), int(row["rank"])
            wave = tuple(int(row[k]) for k in ("round", "part", "wave"))
            calls, matched = int(row["sync_calls"]), int(row["sync_matched"])
            s = {k: float(row[k]) for k in timers}
        except (KeyError, ValueError) as exc:
            raise RuntimeError("Invalid synchronization profile in {}: {}".format(log, line)) from exc
        if (calls < 0 or matched != min(calls, 128)
                or not all(math.isfinite(v) and v >= 0 for v in s.values())
                or abs(s["pull_s"] + s["dp_s"] + s["second_commit_s"] - s["filter_s"]) > tol
                or abs(s["pull_local_s"] + s["pull_comm_s"] + s["pull_wait_s"] - s["pull_s"]) > tol
                or abs(s["pull_comm_s"] + s["pull_wait_s"] - s["pull_mpi_s"]) > tol
                or s["fetch_hidden_mpi_s"] > s["fetch_mpi_s"] + tol
                or s["select_mpi_s"] > s["select_s"] + tol or s["cache_mpi_s"] > s["cache_s"] + tol
                or s["select_wait_s"] > s["select_mpi_s"] + tol
                or s["cache_wait_s"] > s["cache_mpi_s"] + tol
                or s["first_wait_s"] > s["pull_wait_s"] + tol):
            raise RuntimeError("Inconsistent pull timing in {}: {}".format(log, line))
        steps.setdefault(step, []).append((rank, wave, s["first_sync_s"], s["first_wait_s"]))
    if not steps:
        raise RuntimeError("Missing synchronization profiles in {}".format(log))
    for step, group in steps.items():
        if (sorted(r[0] for r in group) != list(range(ranks)) or len({r[1] for r in group}) != 1):
            raise RuntimeError("Incomplete synchronization profiles at step {} in {}".format(step, log))
        fastest = min(r[2] for r in group)
        for rank, _, first, wait in group:
            if abs(first - fastest - wait) > tol:
                raise RuntimeError("Incorrect first wait at step {} rank {} in {}".format(step, rank, log))


def run(args, path, fasta, threshold, ranks, forced, extra=(), mode=0, coverage_mode=0, coverage="0.80",
        timing_parts=None, tmp_dir=None):
    path.mkdir()
    cmd = [args.cpu]
    if ranks:
        cmd = [args.mpirun] + shlex.split(args.mpirun_args) + ["-np", str(ranks), args.mpi]
    outputs = [path / "clusters.tsv", path / "representatives.fa"]
    cmd += ["easy-cluster", "-i", str(fasta), "-o", str(outputs[0]),
            "--rep-fasta", str(outputs[1]), "--tmp-dir", str(tmp_dir or path),
            "-s", str(threshold), "--cov", str(coverage), "--cov-mode", str(coverage_mode),
            "--cluster-mode", str(mode), "-t", str(args.threads), "--no-progress"]
    if forced:
        cmd.append("--force-mpi")
    cmd.extend(extra)
    log = path / "run.log"
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), CUDA_VISIBLE_DEVICES="")
    if timing_parts:
        env["YCLUST_LSH_TIMING"] = "1"
    with log.open("w") as out:
        out.write(" ".join(shlex.quote(x) for x in cmd) + "\n")
        out.flush()
        subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, check=True, env=env)
    text = log.read_text(errors="replace")
    if timing_parts:
        records = re.findall(r"\[LSH timing\] (.+)", text)
        rounds = re.findall(r"\[Round\s+(\d+)\].+? \(([\d.]+) ms\)", text)
        if not records or len(records) != len(rounds):
            raise RuntimeError("Missing or duplicate round timings in {}".format(log))
        for line, (index, ms) in zip(records, rounds):
            row = dict(re.findall(r"(\w+)=([\d.]+)", line))
            phases = [float(row[key]) for key in ("prepare_s", "sort_s", "buckets_s", "validate_cc_s")]
            if (row["round"] != index or int(row["parts"]) != timing_parts or min(phases) < 0
                    or abs(sum(phases) - float(row["total_s"])) > 5e-9
                    or abs(sum(phases) * 1000 - float(ms)) > 0.051):
                raise RuntimeError("Inconsistent LSH timing in {}: {}".format(log, line))
    if "--mpi-basin-profile" not in extra and "[MPI basin]" in text:
        raise RuntimeError("Unexpected opt-in basin profile in {}".format(log))
    if "--mpi-cache-profile" not in extra and ("[MPI cache]" in text or "[MPI traffic]" in text):
        raise RuntimeError("Unexpected opt-in cache profile in {}".format(log))
    if "--mpi-bucket-profile" not in extra and "[MPI bucket profile]" in text:
        raise RuntimeError("Unexpected opt-in bucket profile in {}".format(log))
    if "--mpi-bucket-sync-profile" in extra:
        check_sync_profile(text, ranks, log)
    elif "[P16 sync]" in text:
        raise RuntimeError("Unexpected opt-in synchronization profile in {}".format(log))
    if "--mpi-push-sequences" not in extra and "[MPI] Bucket push:" in text:
        raise RuntimeError("Unexpected sequence push in {}".format(log))
    if "--mpi-cc-delta-mib" not in extra and "[MPI] CC flatten:" in text:
        raise RuntimeError("Unexpected incremental CC in {}".format(log))
    if forced or ranks > 1:
        if ranks > 1 and "--mpi-coordinator" not in extra:
            shards = re.findall(r"Parent shard on rank 0: (\d+) of (\d+) \((\d+) bytes/ID\)", text)
            full = re.search(r"Ingested (\d+) sequences", text)

            def valid_cut(local, n):
                if "--mpi-local-cc" in extra and full and n == int(full[1]):
                    if fasta.is_dir() and not (fasta / "manifest.txt").exists():
                        return local == n // ranks
                    # FASTA byte cuts and pre-existing disk shards may be uneven.
                    return local <= n and "labels=in-bucket" in text
                return local == (n + ranks - 1) // ranks

            if not shards or any(not valid_cut(int(local), int(n)) or
                                 int(width) != (8 if "--force-64bit" in extra else 4)
                                 for local, n, width in shards):
                raise RuntimeError("Invalid parent distribution in {}".format(log))
        if not all(marker in text for marker in (
                "[MPI easy-cluster] Ingested ", "across {} MPI ranks on ".format(ranks),
                "MPI Summary ({} ranks x {} threads)".format(ranks, args.threads))):
            raise RuntimeError("Missing distributed execution evidence in {}".format(log))
    elif "MPI Summary (" in text or "LSH Grouping Time" not in text:
        raise RuntimeError("Missing ordinary execution evidence in {}".format(log))
    return [sha256(p) for p in outputs]


def check_rounds(reference, distributed, require_rounds=True):
    """Compare work before FinalCluster can mask differences in candidate filtering."""
    log = distributed / "run.log"
    text = log.read_text(errors="replace")
    expected = (reference / "run.log").read_text(errors="replace")
    # Drop per-round wall time, retaining the full bucket, cache, DP and CC counters.
    pattern = r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)"
    rounds = re.findall(pattern, expected)
    actual = re.findall(pattern, text)
    if (require_rounds and not rounds) or rounds != actual:
        for i, (left, right) in enumerate(zip(rounds, actual)):
            if left != right:
                raise RuntimeError("LSH round {} differs in {}\nCPU {}\nMPI {}".format(
                    i, log, left, right))
        raise RuntimeError("Expected {} LSH rounds, got {} in {}".format(
            len(rounds), len(actual), log))

    return [line for _, line in rounds]


def check_dp_metrics(text, rounds, log):
    """Reconcile logical DP calls with local work and coordinator replay."""
    match = re.search(r"Bucket DP: local_waves=(\d+) local_tasks=(\d+) local_passed=(\d+) replay_tasks=(\d+)", text)
    if not match:
        raise RuntimeError("Missing bucket DP accounting in {}".format(log))
    waves, local, passed, replay = map(int, match.groups())
    total = sum(int(re.search(r"\bdp=(\d+)", r)[1]) for r in rounds)
    if passed > local or local > total or local + replay < total or (not waves and local):
        raise RuntimeError("Inconsistent DP counts in {}".format(log))
    rss = re.search(r"peak_rss_kib_by_rank=([0-9,]+)", text)
    ranks = int(re.search(r"MPI Summary \((\d+) ranks", text)[1])
    if not rss or len(rss[1].split(",")) != ranks:
        raise RuntimeError("Missing per-rank memory statistics in {}".format(log))
    stages = {}
    for line in text.splitlines():
        if not line.startswith("[MPI metrics] stage="):
            continue
        fields = dict(t.split("=") for t in line.split()[2:])
        stages[fields["stage"]] = fields
        if fields["sent_bytes"] != fields["recv_bytes"]:
            raise RuntimeError("Unbalanced MPI traffic in {}: {}".format(log, line))
    if int(stages.get("LocalDP", {}).get("work", 0)) != local:
        raise RuntimeError("Mismatched local DP work in {}".format(log))
    # The replay counter counts candidates before deduplication. Without
    # replay every logical DP call must be charged to its bucket owner once.
    if not replay:
        alignments = re.findall(r"\[MPI\] LSH alignments on workers: (\d+) of (\d+)", text)
        rank0 = int(stages.get("LocalDP", {}).get("rank0_work", 0))
        if (local != total or "CoordinatorDP" in stages or
                alignments != [(str(total - rank0), str(total))]):
            raise RuntimeError("Owner-local DP differs from the CPU work in {}".format(log))
    return waves, local, passed, replay


def check_lsh(reference, distributed, require_buckets=True):
    rounds = check_rounds(reference, distributed)
    log = distributed / "run.log"
    text = log.read_text(errors="replace")
    passes = list(map(int, re.findall(r"Parent shard on rank 0: \d+ of (\d+)", text)))
    rows = sum(passes)
    _, _, _, replay = check_dp_metrics(text, rounds, log)
    # Below 5M active rows there is no root cache whose updates could
    # depend on the CPU's SIMD packet boundaries.
    if passes and max(passes) < 5000000 and replay:
        raise RuntimeError("Unexpected coordinator replay on a small pass in {}".format(log))
    assignments = re.findall(r"Assignment shard on rank 0: (\d+) of (\d+)", text)
    active = re.findall(r"Active shard on rank 0: (\d+) of (\d+)", text)
    if (not passes or len(assignments) != 1 or int(assignments[0][1]) != passes[0]
            or int(assignments[0][0]) > passes[0]
            or [int(total) for _, total in active] != passes[1:]
            or any(int(local) > int(assignments[0][0]) for local, _ in active)):
        raise RuntimeError("Invalid assignment or active shard in {}".format(log))
    expected = (reference / "run.log").read_text(errors="replace")
    for pattern in [r"Total Clusters\s*:\s*(\d+ \(singletons: \d+, max_size: \d+\))",
                    r"BoundaryCheck\] Verified (\d+).*?re-homed (\d+)",
                    r"Non-Singleton Basins\s*:\s*(.*?Top5=\[[^\]]*\])"]:
        reference_values = re.findall(pattern, expected)
        if not reference_values and "BoundaryCheck" not in pattern:
            raise RuntimeError("Missing cluster statistics in {}".format(reference))
        if re.findall(pattern, text) != reference_values:
            raise RuntimeError("Cluster or boundary statistics mismatch in {}".format(log))
    for pattern in [r"\[FinalCluster\] Refining (\d+ .*?\])",
                    r"\[FinalCluster\] Completed pass in .*? \(banded_dp=(\d+), fast_stars=(\d+)"]:
        if re.findall(pattern, text) != re.findall(pattern, expected):
            raise RuntimeError("Pass-level basin summary differs in {}".format(log))
    summaries = re.findall(r"\[FinalCluster\] Refining (\d+) .*?\(seqs=(\d+)", text)
    descriptors = re.findall(r"Basin descriptors on rank 0: (\d+) \(max per rank (\d+)\)", text)
    if len(summaries) != len(descriptors):
        raise RuntimeError("Missing descriptor counts in {}".format(log))
    if summaries:
        stats = {s: int(n) for s, n in re.findall(r"\[MPI metrics\] stage=(\w+) work=(\d+)", text)}
        for (count, _), (root, peak) in zip(summaries, descriptors):
            if not 0 <= int(root) <= int(peak) <= int(count):
                raise RuntimeError("Invalid descriptor distribution in {}".format(log))
        dp = sum(map(int, re.findall(r"\[FinalCluster\] Completed pass in .*? \(banded_dp=(\d+)", text)))
        if (stats.get("BasinSchedule") != sum(int(n) for n, _ in summaries)
                or stats.get("Basin") != sum(int(n) for _, n in summaries)
                or stats.get("BasinCompute") != dp):
            raise RuntimeError("Inconsistent distributed basin work in {}".format(log))
    for field in ("Sketch rows", "LSH buckets"):
        match = re.search(r"\[MPI\] " + field + r" on workers: (\d+) of (\d+)", text)
        if not match:
            raise RuntimeError("Missing {} evidence in {}".format(field, log))
        workers, total = map(int, match.groups())
        if field == "Sketch rows" and total != rows:
            raise RuntimeError("Sketched {} rows for {} active sequences in {}".format(
                total, rows, log))
        # A handful of very large buckets may all hash to rank zero.
        if workers > total or (not workers and (field != "LSH buckets" or require_buckets)):
            raise RuntimeError("Unexpected worker count for {} in {}".format(field, log))
    return rounds


def check_input_order(args, root, fasta):
    """Cross the gzip wave boundary more than twice, with a partial last wave."""
    compressed = root / "many-waves.fa.gz"
    with gzip.open(str(compressed), "wt") as stream:
        for line in fasta.read_text().splitlines():
            if line.startswith(">"):
                stream.write(">  " + line[1:] + " " + ("d" * 35000) + "\r\n")
            else:
                stream.write(line.lower() + "-\r\n")
    flags = ["--keep-descriptions", "--force-64bit", "--mmseqs-tsv"]
    cpu = run(args, root / "gzip-cpu", compressed, 0.90, 0, False, flags)
    mpi = run(args, root / "gzip-mpi", compressed, 0.90, 2, False,
              flags + ["--mpi-shm-size", "1"])
    if cpu != mpi:
        raise RuntimeError("Compressed input output mismatch in {}".format(root))
    check_lsh(root / "gzip-cpu", root / "gzip-mpi")
    print("Multi-wave gzip, descriptions, non-shared shards and 64-bit IDs match.")


def check_large_basins(args, root, fast):
    """Cross the fast-mode tier cutoff or the full 16,384-member cutoff."""
    root = root / ("fast-tier" if fast else "full-tier")
    root.mkdir()
    count = 280 if fast else 16400
    rng = random.Random(1049)
    families = ["".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(113))
                for _ in range(4)]
    fasta = root / "large.fa"
    with fasta.open("w") as f:
        for i in range(count):
            for j, seq in enumerate(families):
                f.write(">family{}_{}\n{}\n".format(j, i, seq))
    flags = ["--no-cascade"] + (["--fast"] if fast else ["--radix-bits", "2"])
    cpu = run(args, root / "large-cpu", fasta, 0.90, 0, False, flags)
    path = root / "large-mpi"
    mpi = run(args, path, fasta, 0.90, 2, False, flags + ["--mpi-shm-size", "1"])
    text = (path / "run.log").read_text()
    if (cpu != mpi or "max_basin={},".format(count) not in text or
            "FinalCluster basins on workers: 2 of 4" not in text or
            "Giant basins: count=4 members={} ".format(4 * count) not in text or
            "max_count=2 max_members={} ".format(2 * count) not in text):
        raise RuntimeError("Large basin test failed in {}".format(root))
    rounds = check_lsh(root / "large-cpu", path, require_buckets=False)
    if not fast and "max={},".format(count) not in rounds[0]:
        raise RuntimeError("Missing cross-shard super-bucket in {}".format(path))
    if not fast:
        # A single basin exceeds the planning window. Its remote suffix must
        # stay accessible after the next batch replaces the previous rows.
        rma = root / "large-rma"
        opts = flags + ["--mpi-shm-size", "1", "--mpi-sequence-rma", "--mpi-cache-mib", "1",
                        "--mpi-local-cc", "--mpi-basin-profile"]
        if run(args, rma, fasta, 0.90, 2, False, opts) != cpu:
            raise RuntimeError("Oversized RMA basin changed output in {}".format(rma))
        check_rounds(root / "large-cpu", rma)
        check_basin_profile(rma, "members")
        stats = (rma / "run.log").read_text()
        if not re.search(r"miss_length=[1-9]", stats) or "Giant basins: count=4 " not in stats:
            raise RuntimeError("Missing oversized basin fallback in {}".format(rma))


def check_basin_profile(path, weight, ranks=2, scalar_first=False, parallel_scan=False):
    """Validate per-pass counters independently of the kernel's screening and retries."""
    log = path / "run.log"
    text = log.read_text(errors="replace")
    rows = [dict(token.split("=", 1) for token in line.split()[2:])
            for line in text.splitlines() if line.startswith("[MPI basin] ")]
    summaries = re.findall(r"\[FinalCluster\] Refining (\d+) .*?\(seqs=(\d+)", text)
    calls = re.findall(r"\[FinalCluster\] Completed pass in .*? \(banded_dp=(\d+), fast_stars=(\d+)", text)
    threads = int(re.search(r"MPI Summary \(\d+ ranks x (\d+) threads", text)[1])
    if not rows or len(rows) != ranks * len(summaries) or len(summaries) != len(calls):
        raise RuntimeError("Incomplete per-rank basin profile in {}".format(log))
    for i, ((basins, members), (dp, stars)) in enumerate(zip(summaries, calls)):
        group = rows[i * ranks:(i + 1) * ranks]
        if ([int(row["rank"]) for row in group] != list(range(ranks))
                or any(row["weight"] != weight for row in group)):
            raise RuntimeError("Wrong rank or weight in {}".format(log))
        for field, expected in (("basins", basins), ("members", members), ("dp", dp), ("stars", stars)):
            if sum(int(row[field]) for row in group) != int(expected):
                raise RuntimeError("Pass {} {} total differs in {}".format(i, field, log))
    tiers = ("giant", "medium", "micro")
    for row in rows:
        phases = ("prepare", "align", "cover", "residual", "finish")
        chunks = int(row["scan_chunks"])
        scanned = int(row["scan_members"])
        if (int(row["parallel_scan"]) != int(parallel_scan)
                or not 0 <= int(row["scan_assisted"]) <= scanned <= int(row["members"])
                or not 0 <= chunks <= scanned or bool(chunks) != bool(scanned)
                or (not parallel_scan and chunks)):
            raise RuntimeError("Invalid shared scan counters in {}".format(log))
        if int(row["scalar_first"]) != int(scalar_first):
            raise RuntimeError("Wrong scalar dispatch policy in {}".format(log))
        if sum(float(row[k + "_s"]) for k in phases) > float(row["medium_s"]) + 1e-7:
            raise RuntimeError("Medium phase times exceed the tier time in {}".format(log))
        for name in phases:
            tail = float(row[name + "_tail_s"])
            if not 0 <= tail <= float(row[name + "_s"]) + 1e-7:
                raise RuntimeError("Invalid worker finish times in {}".format(log))
            if name in ("align", "residual"):
                last = int(row[name + "_scalar_last"])
                batches = int(row[name + "_batches"])
                if (not 0 <= last <= batches <= int(row["waves"])
                        or last > int(row[name + "_fallbacks"])
                        or not 0 <= float(row[name + "_scalar_tail_s"]) <= tail + 1e-7):
                    raise RuntimeError("Invalid scalar batch diagnostics in {}".format(log))
        for suffix, total in (("dp", "dp"), ("cells", "executed_cells"), ("issued", "simd_issued")):
            if sum(int(row[t + "_" + suffix]) for t in tiers) != int(row[total]):
                raise RuntimeError("Tier {} total differs in {}".format(total, log))
        # Times are printed to eight decimals. Slot residuals include idle time.
        wall, dp_time = float(row["compute_s"]), float(row["dp_thread_s"])
        remaining = max(0, threads * wall - dp_time)
        dp_cpu, other_cpu = float(row["dp_cpu_s"]), float(row["non_dp_cpu_s"])
        if not (dp_cpu >= 0 and other_cpu >= 0 and
                math.isclose(dp_cpu + other_cpu, float(row["cpu_s"]), abs_tol=1e-5)):
            raise RuntimeError("Invalid per-rank CPU accounting in {}".format(log))
        if (not math.isclose(sum(float(row[t + "_dp_thread_s"]) for t in tiers), dp_time, abs_tol=3e-8)
                or sum(float(row[t + "_s"]) for t in tiers) > wall + 3e-8
                or not math.isclose(float(row["other_slot_s"]), remaining, abs_tol=(threads + 2) * 1e-8)):
            raise RuntimeError("Invalid tier or slot timings in {}".format(log))
        simd, issued = int(row["simd_cells"]), int(row["simd_issued"])
        executed = int(row["executed_cells"])
        pairs = int(row["simd_pairs"]) + int(row["scalar_pairs"])
        if (not 0 <= int(row["screen_cells"]) <= executed <= int(row["estimated_cells"])
                or not 0 <= int(row["screen_pairs"]) <= pairs
                or not 0 <= simd <= issued
                or (simd and not 0 < int(row["packets"]) <= int(row["simd_pairs"]))
                or executed != simd + int(row["scalar_cells"])
                or not math.isclose(float(row["simd_util"]), simd / issued if issued else 0, abs_tol=1e-5)
                or any(not 0 <= float(row[k]) < math.inf
                       for k in ("dp_thread_s", "compute_s", "other_slot_s", "cpu_s"))):
            raise RuntimeError("Invalid DP work counters in {}: {}".format(log, row))
    return rows


def check_parallel_scan(args, root):
    """Force graph construction for medium basins with no inherited edges."""
    rng = random.Random(737)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    fasta = root / "scan.fa"
    with fasta.open("w") as out:
        for family in range(5):
            parent = "".join(rng.choices(alphabet, k=400))
            for i in range(144):
                seq = list(parent)
                for pos in rng.sample(range(len(seq)), 12):
                    seq[pos] = rng.choice(alphabet)
                out.write(">item{}_{}\n{}\n".format(family, i, "".join(seq)))
    for variant, extra in (("normal", []), ("fast-wide", ["--fast", "--force-64bit"])):
        flags = ["--no-cascade", "--no-edge-inherit"] + extra
        cpu, mpi = root / ("scan-cpu-" + variant), root / ("scan-mpi-" + variant)
        expected = run(args, cpu, fasta, 0.90, 0, False, flags)
        flags += ["--mpi-shm-size", "1", "--mpi-basin-profile", "--mpi-basin-parallel-scan"]
        if run(args, mpi, fasta, 0.90, 2, False, flags) != expected:
            raise RuntimeError("Parallel basin scan differs from CPU in {}".format(mpi))
        check_lsh(cpu, mpi, require_buckets=False)
        rows = check_basin_profile(mpi, "members", parallel_scan=True)
        if args.threads > 1 and not any(int(r["scan_chunks"]) for r in rows):
            raise RuntimeError("No parallel scans exercised in {}".format(mpi))


def check_basin_weights(args, root, fasta):
    """Invert the order of giant, medium and micro basins under residue weighting."""
    mixed = root / "mixed-lengths.fa"
    rng = random.Random(390)
    with mixed.open("w") as out:
        for count, length in [(260, 100), (23, 700), (14, 2100), (12, 2449)]:
            seq = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(length))
            for i in range(count):
                # 29,385 vs 29,388 residues. Using the root's length for
                # this shorter child would reverse the first two jobs.
                record = seq[:-15] if count == 14 and i == 13 else seq
                out.write(">family{}_{}\n{}\n".format(count, i, record))
    flags = ["--fast", "--no-cascade"]
    cpu = root / "mixed-cpu"
    reference = run(args, cpu, mixed, 0.90, 0, False, flags)
    # The 14-member micro basin precedes the 260-member giant in residue order
    # on rank 1. Refinement must restore the member-count tiers on each rank.
    for weight, expected in [("members", [(1, 260, 26000), (3, 49, 74873)]),
                             ("residues", [(2, 35, 45488), (2, 274, 55385)])]:
        path = root / ("mixed-" + weight)
        extra = ["--mpi-basin-profile"]
        if weight == "residues":
            extra += ["--mpi-basin-weight", weight, "--mpi-basin-scalar-first"]
        if run(args, path, mixed, 0.90, 2, False, flags + extra) != reference:
            raise RuntimeError("Mixed-length basin output differs in {}".format(path))
        check_lsh(cpu, path, require_buckets=False)
        rows = check_basin_profile(path, weight, scalar_first=(weight == "residues"))
        if not any(int(row["waves"]) for row in rows):
            raise RuntimeError("No medium wave exercised in {}".format(path))
        actual = [tuple(int(row[k]) for k in ("basins", "members", "residues")) for row in rows]
        if actual != expected or "Giant basins: count=1 members=260 " not in (path / "run.log").read_text():
            raise RuntimeError("Incorrect mixed-tier placement in {}: {}".format(path, actual))

    # The duplicate prepass does no basin DP. The second pass exercises the
    # actual alignment kernels with wide IDs and a non-shared active subset.
    cpu, mpi = root / "profile-cpu", root / "profile-residues"
    flags = ["--force-64bit"]
    reference = run(args, cpu, fasta, 0.50, 0, False, flags)
    extra = ["--mpi-shm-size", "1", "--mpi-basin-weight", "residues", "--mpi-basin-profile",
             "--mpi-basin-scalar-first", "--mpi-basin-parallel-scan"]
    if run(args, mpi, fasta, 0.50, 2, False, flags + extra) != reference:
        raise RuntimeError("Residue-weighted cascade output differs in {}".format(mpi))
    check_lsh(cpu, mpi)
    rows = check_basin_profile(mpi, "residues", scalar_first=True, parallel_scan=True)
    if (len(rows) != 4 or any(int(r["executed_cells"]) for r in rows[:2])
            or not all(sum(int(r[k]) for r in rows[2:]) > 0
                       for k in ("dp", "estimated_cells", "executed_cells"))):
        raise RuntimeError("Expected a profiled second pass in {}".format(mpi))
    tool = Path(__file__).resolve().parents[1] / "tools" / "mpi_basin_profile.py"
    report = subprocess.check_output([sys.executable, str(tool), "--csv", str(mpi / "run.log")],
                                     universal_newlines=True)
    dp = [row for row in csv.DictReader(report.splitlines()) if row["metric"] == "dp"]
    if ([r["pass"] for r in dp] != ["1", "2"] or float(dp[0]["mean"]) != 0 or
            float(dp[1]["max"]) != max(int(row["dp"]) for row in rows[2:])):
        raise RuntimeError("Profile summary mixed cascade passes in {}".format(mpi))


def check_bucket_push(path, record_bytes=None):
    """Prove the split-node fixture actually used the pushed payload for filtering."""
    log = path / "run.log"
    text = log.read_text(errors="replace")
    counters = re.findall(r"\[MPI\] Bucket push: records=(\d+), packed bytes=(\d+)", text)
    if len(counters) != 1:
        raise RuntimeError("Missing or duplicate bucket push totals in {}".format(log))
    records, packed = map(int, counters[0])
    if not records or not packed or (record_bytes and packed != record_bytes * records):
        raise RuntimeError("Invalid pushed payload size in {}".format(log))
    # Coordinator replay and basin refinement can still consult the original source.
    filters = [dict(token.split("=", 1) for token in line.split()[2:])
               for line in text.splitlines() if line.startswith("[MPI cache] ") and " stage=Filter " in line]
    if (not any(int(row["remote_decodes"]) for row in filters)
            or any(int(row[k]) for row in filters for k in ("file_decodes", "file_lengths", "requested"))):
        raise RuntimeError("Expected remote filter decodes without file reads or pulls in {}".format(log))


def check_cache_profile(path, mode):
    """Reconcile the two-rank profile with independent stage and cache totals."""
    log = path / "run.log"
    text = log.read_text(errors="replace")

    def rows(prefix):
        return [dict(token.split("=", 1) for token in line.split()[2:])
                for line in text.splitlines() if line.startswith(prefix)]

    cache, traffic = rows("[MPI cache] "), rows("[MPI traffic] ")
    stages = {row["stage"]: row for row in rows("[MPI metrics] stage=")}
    for records in (cache, traffic):
        keys = {(r["rank"], r["stage"]) for r in records}
        if len(keys) != len(records) or {rank for rank, _ in keys} != {"0", "1"}:
            raise RuntimeError("Missing or duplicate rank/stage profiles in {}".format(log))
    if len(cache) != len(traffic) or {(r["rank"], r["stage"]) for r in cache} != keys:
        raise RuntimeError("Cache and traffic stage coverage differs in {}".format(log))
    # The detailed traffic rows also include stages idle on every rank.
    reported = {t["stage"] for t in traffic}
    if not set(stages) <= reported or not any(int(t["route_messages"]) for t in traffic):
        raise RuntimeError("Missing MPI traffic in {}".format(log))
    for stage in reported:
        summary = stages.get(stage, {})
        group = [t for t in traffic if t["stage"] == stage]
        if (len(group) != 2 or sum(int(t["route_sent_bytes"]) for t in group)
                != sum(int(t["route_recv_bytes"]) for t in group)):
            raise RuntimeError("Unbalanced route traffic for {} in {}".format(stage, log))
        for field in ("work", "sent_bytes", "recv_bytes"):
            amounts = {t["rank"]: int(t[field]) for t in group}
            if (sum(amounts.values()) != int(summary.get(field, 0))
                    or amounts["0"] != int(summary.get("rank0_" + field, 0))):
                raise RuntimeError("Traffic mismatch for {} {} in {}".format(stage, field, log))
    for row in cache:
        c = {k: int(v) for k, v in row.items() if k not in ("rank", "stage")}
        if (not 0 <= c["remote_lengths"] <= c["length_calls"]
                or not 0 <= c["file_decodes"] <= c["remote_decodes"] <= c["decode_calls"]
                or not 0 <= c["fetched"] <= c["unique"] <= c["requested"]
                or c["remote_bytes"] != 640 * c["remote_decodes"]
                or c["file_bytes"] != 640 * c["file_decodes"]
                or c["fetched_bytes"] != 640 * c["fetched"]
                or (c["remote_decodes"] > 0) != (c["est_remote_decode_ids"] > 0)
                or (c["remote_lengths"] > 0) != (c["est_remote_length_ids"] > 0)):
            raise RuntimeError("Invalid cache accounting in {}: {}".format(log, row))

    def total(field):
        return sum(int(row[field]) for row in cache)

    decoded = {r["stage"] for r in cache if int(r["decode_calls"])}
    if not {"Filter", "BasinCompute"} <= decoded or not total("length_calls"):
        raise RuntimeError("Missing instrumented sequence accesses in {}".format(log))
    if (any(total(field) for field in ("file_lengths", "file_decodes", "file_bytes", "page_hits",
                                        "page_fills", "page_bytes", "opens"))
            or "Sequence cache: file" in text or "rank 0 replica" in text):
        raise RuntimeError("Unexpected file cache or coordinator replica in {}".format(log))
    data = re.search(r"\[P13\] RMA records=(\d+) packed_bytes=(\d+).* peak_cache_bytes=(\d+)", text)
    if mode == "shared" and "(shared input)" in text:
        if data or total("remote_lengths") or total("remote_decodes") or total("fetched"):
            raise RuntimeError("Shared input used remote transport in {}".format(log))
        return
    # With small /dev/shm or a multi-host launcher, even the shared fixture
    # can require remote access. Only the forced split cases set a 1 MiB cap.
    if (not data or not total("fetched") or not total("remote_decodes")
            or int(data[3]) <= 0 or (mode != "shared" and int(data[3]) > (1 << 20))
            or (total("fetched"), total("fetched_bytes")) != (int(data[1]), int(data[2]))):
        raise RuntimeError("RMA budget or transfer accounting mismatch in {}".format(log))


def check_bucket_profile(path, ranks, enabled, expect_launch=None):
    """Require a worker launch, not a scheduling-dependent time intersection."""
    log = path / "run.log"
    rows = re.findall(r"\[MPI bucket profile\] rank=(\d+) enabled=([01]) windows=(\d+) overlapped=(\d+) launched=(\d+)",
                      log.read_text(errors="replace"))
    if sorted(int(row[0]) for row in rows) != list(range(ranks)):
        raise RuntimeError("Missing or duplicate bucket profiles in {}".format(log))
    if any(bool(int(active)) != enabled or not (int(overlap) <= int(launched) <= int(windows))
           for _, active, windows, overlap, launched in rows):
        raise RuntimeError("Invalid bucket overlap accounting in {}".format(log))
    if expect_launch is None:
        expect_launch = enabled
    if any(int(row[4]) for row in rows) != expect_launch:
        raise RuntimeError("Unexpected bucket overlap activity in {}".format(log))


def check_cache_modes(args, root):
    # Each half exceeds 1 MiB packed, with identical partners on opposite ranks.
    # Constant 1,024-residue records give an independent 640-byte payload check.
    rng = random.Random(583)
    families = ["".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=1024)) for _ in range(1664)]
    fasta, db = root / "cache.fa", root / "cache.dist_aastore"
    with fasta.open("w") as out:
        for copy in range(2):
            for index, seq in enumerate(families):
                out.write(">pair{}_{}\n{}\n".format(index, copy, seq))
    cmd = [args.mpirun] + shlex.split(args.mpirun_args) + ["-np", "2", args.mpi, "makedb",
           "--sharded-db", "-i", str(fasta), "-o", str(db), "-t", str(args.threads)]
    with (root / "cache-build.log").open("w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, OMP_NUM_THREADS=str(args.threads), CUDA_VISIBLE_DEVICES=""))
    flags = ["--fast", "--no-cascade", "--no-edge-inherit", "-m", "2"]
    cpu = root / "cache-cpu"
    reference = run(args, cpu, fasta, 0.90, 0, False, flags)
    for mode in ("shared", "default", "prefetch", "push", "demand", "relay", "overlap",
                 "rma", "rma-overlap", "packed", "packed-overlap"):
        path = root / ("cache-" + mode)
        extra = list(flags)
        transport = mode.split("-", 1)[0]
        if mode != "relay" and not mode.endswith("overlap"):
            extra.append("--mpi-cache-profile")
        if mode != "shared":
            extra += ["--mpi-shm-size", "1", "--mpi-cache-mib", "1"]
        if mode == "prefetch":
            extra.append("--mpi-prefetch")
        if mode == "push":
            extra.append("--mpi-push-sequences")
        if transport in ("rma", "packed"):
            extra += ["--mpi-sequence-" + transport, "--mpi-local-cc", "--mpi-bucket-profile"]
            if mode.endswith("-overlap"):
                extra += ["--mpi-bucket-overlap", "--mpi-parallel-buckets"]
        demand = mode in ("demand", "relay", "overlap")
        if demand or mode == "shared":
            extra += ["--mpi-parallel-buckets", "--mpi-prefetch", "--mpi-bucket-on-demand",
                      "--mpi-bucket-profile"]
        if mode in ("shared", "relay", "overlap"):
            extra.append("--mpi-bucket-overlap")
        if mode == "relay":
            extra += ["--mpi-group-size", "1"]
        if run(args, path, db, 0.90, 2, False, extra) != reference:
            raise RuntimeError("Cache profiling changed CPU output in {}".format(path))
        check_lsh(cpu, path)
        text = (path / "run.log").read_text()
        if "--mpi-bucket-profile" in extra:
            enabled = ("--mpi-bucket-overlap" in extra and args.threads >= 2
                       and "--mpi-cache-profile" not in extra and "(partitioned input)" in text)
            check_bucket_profile(path, 2, enabled=enabled)
        if "(partitioned input)" in text:
            expected = "get" if transport == "rma" else "packed"
            if "transport=" + expected not in text:
                raise RuntimeError("Unexpected sequence transport in {}".format(path))
            if expected == "packed":
                requests = re.search(r"\bpacked_requests=(\d+)", text)
                records = re.search(r"\[P13\] RMA records=(\d+)", text)
                if not requests or not records or not 0 < int(requests[1]) < int(records[1]):
                    raise RuntimeError("Expected multi-record replies in {}".format(path))
            if mode != "push":
                counters = re.search(r"bucket_records=(\d+) bucket_bytes=(\d+)", text)
                if not counters or not int(counters[1]) or int(counters[2]) != 640 * int(counters[1]):
                    raise RuntimeError("Missing or invalid on-demand payload in {}".format(path))
        if mode == "push":
            check_bucket_push(path, record_bytes=640)
        if "--mpi-cache-profile" not in extra:
            continue
        check_cache_profile(path, mode)
        tool = Path(__file__).resolve().parents[1] / "tools" / "mpi_cache_profile.py"
        summary = subprocess.check_output([sys.executable, str(tool), str(path / "run.log")])
        if b"sum_rank_est_remote_decode_ids" not in summary or b",BasinCompute," not in summary:
            raise RuntimeError("Missing cache summary in {}".format(path))


def check_component_path(log, flags):
    """The same output can result from both algorithms on a small fixture."""
    mode = "ordered-uf" if "--ordered-uf" in flags else "cc"
    limited = mode == "ordered-uf" and "--no-uf-root-length-limit" not in flags
    passes = re.findall(r"\[UF\] min_root_ratio=([\d.]+).*?mode=([\w-]+)", log.read_text())
    if not passes or any(actual != mode or (float(ratio) > 0) != limited
                         for ratio, actual in passes):
        raise RuntimeError("Unexpected component mode or root length test in {}".format(log))


def check_component_flags(args, root, fasta):
    """Exercise the precomputed-sketch command and reject ignored legacy options."""
    db, sketch = str(root / "input.aastore"), str(root / "input.sketch")
    threads = ["-t", str(args.threads)]
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), CUDA_VISIBLE_DEVICES="")
    with (root / "build-sketch.log").open("w") as out:
        for cmd in (["makedb", "-i", str(fasta), "-o", db],
                    ["sketch", "-i", db, "-o", sketch, "--no-progress"]):
            subprocess.run([args.cpu] + cmd + threads, env=env, stdout=out,
                           stderr=subprocess.STDOUT, check=True)
    for i, flags in enumerate([[], ["--ordered-uf"], ["--ordered-uf", "--no-uf-root-length-limit"]]):
        base = root / ("precomputed-" + str(i))
        cmd = [args.cpu, "cluster", "-i", db, "-S", sketch,
               "-o", str(base.with_suffix(".tsv")), "--no-progress"] + threads + flags
        log = base.with_suffix(".log")
        with log.open("w") as out:
            subprocess.run(cmd, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
        check_component_path(log, flags)

    for flag in ("--ordered-uf", "--no-uf-root-length-limit"):
        cmd = [args.mpi, "easy-cluster", "-i", str(fasta), "-o", str(root / "invalid.tsv"),
               "--mpi-sharded-engine", flag]
        result = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if not result.returncode or b"--mpi-sharded-engine does not support" not in result.stdout:
            raise RuntimeError("Expected --mpi-sharded-engine to reject {}".format(flag))

    for flags, message in (
            (["--force-mpi", "--memory-limit", "32"], b"--memory-limit is only supported by OpenMP"),
            (["--mpi-sharded-engine", "--memory-limit", "0"], b"--memory-limit is only supported by OpenMP"),
            (["--force-mpi", "--storage", "disk"], b"require the OpenMP path"),
            (["--force-mpi", "--storage", "full"], b"require the OpenMP path"),
            (["--force-mpi", "--final-buffer-mib", "1"], b"require the OpenMP path"),
            (["--mpi-bucket-window-batches", "2"], b"requires --mpi-bucket-on-demand"),
            (["--mpi-bucket-rotate"], b"requires --mpi-sequence-packed"),
            (["--mpi-bucket-prune"], b"requires --mpi-sequence-packed"),
            (["--mpi-bucket-sync-profile"], b"requires --mpi-bucket-profile"),
            (["--mpi-bucket-overlap"], b"--mpi-bucket-overlap requires --mpi-bucket-on-demand"),
            (["--mpi-bucket-profile"], b"--mpi-bucket-profile requires --mpi-bucket-on-demand"),
            (["--mpi-bucket-on-demand"], b"requires --mpi-prefetch"),
            (["--mpi-bucket-on-demand", "--mpi-prefetch", "--mpi-bucket-overlap", "--mpi-push-sequences"],
             b"excludes --mpi-push-sequences"),
            (["--mpi-sequence-rma", "--mpi-replicate-input"], b"excludes --mpi-replicate-input"),
            (["--mpi-sequence-packed", "--mpi-replicate-input"], b"excludes --mpi-replicate-input"),
            (["--mpi-sequence-packed", "--mpi-push-sequences"], b"and --mpi-push-sequences"),
            (["--mpi-sequence-packed", "--mpi-sequence-rma"], b"excludes --mpi-sequence-rma"),
            (["--mpi-sequence-packed"], b"require at least two MPI ranks"),
            (["--mpi-parallel-buckets", "--mpi-coordinator"], b"require canonical distributed CC"),
            (["--mpi-parallel-buckets", "--no-edge-validate"], b"require canonical distributed CC"),
            (["--mpi-local-cc"], b"requires at least two MPI ranks"),
            (["--mpi-local-cc", "--mpi-cc-delta-mib", "16"], b"requires CPU distributed CC"),
            (["--mpi-local-cc", "--ordered-uf"], b"requires CPU distributed CC"),
            (["--mpi-parallel-buckets"], b"require at least two MPI ranks")):
        cmd = [args.mpi, "easy-cluster", "-i", str(fasta), "-o", str(root / "invalid.tsv")] + flags
        result = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if not result.returncode or message not in result.stdout:
            raise RuntimeError("Expected rejection of {}: {!r}".format(flags, result.stdout))


def check_options(args, root, fasta):
    """Exercise pass-local and global IDs, cache-free edges and skipped tiers."""
    blacklist = root / "blacklist.txt"
    with blacklist.open("w") as out:
        for line in fasta.read_text().splitlines():
            if not line.startswith(">"):
                for pos in range(0, len(line) - 7, 3):
                    out.write(line[pos:pos + 8] + "\n")
    cases = [
        (0.90, 0, 0, ["--fast"]),
        (0.70, 0, 0, ["--no-edge-inherit", "--no-cascade"]),
        (0.70, 1, 0, ["--force-64bit"]),
        (0.50, 2, 0, ["--no-dynamic-setcover", "--stream-sketch-rows"]),
        (0.50, 2, 1, ["--force-64bit", "--no-cascade"]),
        (0.40, 0, 2, ["--no-boundary-check", "--no-hub-tiers"]),
        (0.70, 1, 0, ["--no-edge-validate", "--radix-bits", "2"]),
        (0.50, 0, 0, ["--radix-bits", "2", "--force-64bit", "--stream-sketch-rows"]),
        (0.70, 0, 0, ["--no-cascade", "--radix-bits", "2", "--band-size", "2", "-m", "18"]),
        # The final band mixes columns 15 and 16 across streamed eight-column blocks.
        (0.90, 0, 0, ["--stream-sketch-rows", "--band-size", "3", "-m", "18",
                      "-k", "8", "--alphabet-size", "20", "--no-2d-keying",
                      "--blacklist", str(blacklist)]),
        (0.40, 0, 0, ["--no-final-cluster", "--force-64bit"]),
        (0.70, 0, 1, ["--force-64bit"]),
        (0.70, 0, 0, ["--consolidate-reps", "--no-cascade"]),
        (0.40, 0, 0, ["--no-uf-root-length-limit"]),
        (0.40, 0, 0, ["--ordered-uf"]),
        (0.40, 0, 0, ["--ordered-uf", "--no-uf-root-length-limit"]),
    ]
    for i, (threshold, mode, coverage_mode, flags) in enumerate(cases):
        prefix = "options-{}-".format(i)
        reference = run(args, root / (prefix + "cpu"), fasta, threshold, 0, False,
                        flags, mode, coverage_mode)
        actual = run(args, root / (prefix + "mpi"), fasta, threshold, 2, False,
                     flags + ["--mpi-shm-size", "1"], mode, coverage_mode)
        if reference != actual:
            raise RuntimeError("Option parity failed in {} {}".format(root, prefix))
        shared = run(args, root / (prefix + "shared"), fasta, threshold, 2, False,
                     flags, mode, coverage_mode)
        if reference != shared:
            raise RuntimeError("Shared option parity failed in {} {}".format(root, prefix))
        for suffix in ("cpu", "mpi", "shared"):
            check_component_path(root / (prefix + suffix) / "run.log", flags)
        if "--ordered-uf" in flags or "--no-edge-validate" in flags:
            continue
        cpu_path = root / (prefix + "cpu")
        band = int(flags[flags.index("--band-size") + 1]) if "--band-size" in flags else 1
        if (band == 1 and "--stream-sketch-rows" in flags and
                "RowSpill Sketch" not in (cpu_path / "run.log").read_text()):
            raise RuntimeError("Row-spill fixture did not spill in {}".format(cpu_path))
        for suffix in ("mpi", "shared"):
            rounds = check_lsh(cpu_path, root / (prefix + suffix))
            if band > 1 and len(rounds) != int(flags[flags.index("-m") + 1]) // band:
                raise RuntimeError("Unexpected number of bands in {}".format(cpu_path))


    # Exact coverage gives a zero-width logarithmic length bin. Also cross
    # a block boundary with a non-divisor band stride on streamed input.
    for label, flags in [("exact", []), ("exact-stream", ["--stream-sketch-rows"]),
                         ("exact-band", ["--stream-sketch-rows", "--band-size", "5", "-m", "25"])]:
        cpu, mpi = root / (label + "-cpu"), root / (label + "-mpi")
        reference = run(args, cpu, fasta, 0.90, 0, False, flags, coverage=1.0)
        if run(args, mpi, fasta, 0.90, 2, False, flags, coverage=1.0) != reference:
            raise RuntimeError("Exact-coverage output mismatch in {}".format(mpi))
        check_lsh(cpu, mpi)


def check_basin_execution(args, root, fasta):
    """A hash comparison alone would pass even if all work stayed on rank 0."""
    for ranks in (2, 3):
        if ranks not in args.ranks:
            continue
        flags = ["--force-64bit", "--radix-bits", "1", "--mpi-shm-size", "1"]
        reference = run(args, root / ("reference-" + str(ranks)), fasta, 0.50,
                        ranks, False, flags + ["--mpi-coordinator"])
        path = root / ("distributed-" + str(ranks))
        distributed = run(args, path, fasta, 0.50, ranks, False, flags)
        if reference != distributed:
            raise RuntimeError("Coordinator parity failed in {}".format(path))
        check_lsh(root / ("reference-" + str(ranks)), path)
        text = (path / "run.log").read_text()
        for field in ("CC edges", "FinalCluster basins", "Inherited edges", "LSH alignments"):
            match = re.search(field + r" on workers: (\d+) of (\d+)", text)
            if not match or not 0 < int(match[1]) <= int(match[2]):
                raise RuntimeError("No distributed {} in {}".format(field, path))
    # A single duplicate pair forces both an empty owner and an empty
    # directory partition. The other records must remain singleton clusters.
    if 4 in args.ranks:
        tiny = root / "one-basin.fa"
        tiny.write_text(">a\nACDEFGHIKLMNPQRSTVWY\n>b\nACDEFGHIKLMNPQRSTVWY\n"
                        ">c\nGGGGGGGGGGGGGGGGGGGG\n>d\nPPPPPPPPPPPPPPPPPPPP\n")
        expected = run(args, root / "tiny-cpu", tiny, 0.90, 0, False)
        extra = ["--mpi-shm-size", "1", "--mpi-prefetch", "--mpi-bucket-on-demand",
                 "--mpi-bucket-overlap", "--mpi-bucket-profile"]
        actual = run(args, root / "tiny-mpi", tiny, 0.90, 4, False, extra)
        if expected != actual:
            raise RuntimeError("Single basin parity failed in {}".format(root))
        # A single bucket has no second window to prefetch.
        check_bucket_profile(root / "tiny-mpi", 4, enabled=args.threads >= 2, expect_launch=False)


def check_cc_delta(path, width, budget_mib):
    text = (path / "run.log").read_text(errors="replace")
    changes = re.findall(r"\[MPI\] CC flatten: path=(\w+) changed=(\d+) payload_bytes=(\d+)", text)
    merges = re.findall(r"merged=(\d+) -> components=", text)
    if not changes or len(changes) != len(merges):
        raise RuntimeError("Missing CC round diagnostics in {}".format(path))
    for (mode, changed, payload), merged in zip(changes, merges):
        size = 2 * width * int(merged)
        fits = size <= budget_mib * (1 << 20)
        if (changed != merged or mode != ("delta" if fits else "full")
                or int(payload) != (size if fits else 0)):
            raise RuntimeError("Unexpected CC round diagnostics in {}".format(path))
    return [mode for mode, _, _ in changes]


def check_push_cascade(args, root, fasta):
    """Mix shared and remote records with variable lengths and 64-bit cascade ordinals."""
    cpu, push = root / "push-cpu", root / "push-resident"
    flags = ["--force-64bit", "--radix-bits", "1"]
    expected = run(args, cpu, fasta, 0.50, 0, False, flags)
    extra = ["--mpi-shm-size", "2", "--mpi-cache-profile", "--mpi-push-sequences"]
    if run(args, push, fasta, 0.50, 3, False, flags + extra) != expected:
        raise RuntimeError("Pushed cascade output differs from CPU in {}".format(push))
    check_lsh(cpu, push)
    check_bucket_push(push)
    delta = root / "push-delta"
    extra += ["--mpi-cc-delta-mib", "1", "--mpi-basin-weight", "residues"]
    if run(args, delta, fasta, 0.50, 3, False, flags + extra) != expected:
        raise RuntimeError("Incremental CC cascade differs from CPU in {}".format(delta))
    check_lsh(cpu, delta)
    check_cc_delta(delta, 8, 1)


def wave_input(root, count):
    # Production uses four waves only from 5M rows and 32,768 collision buckets.
    # Short records keep the row count high without adding DP work. Identical
    # copies join across ranks, while partial matches can fail in both rounds.
    rng = random.Random(27381)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    families = ["".join(rng.choices(alphabet, k=64)) for _ in range(196608)]
    fasta = root / "waves.fa"
    with fasta.open("w") as out:
        for i, seq in enumerate(families):
            out.write(">a{}\n{}\n".format(i, seq))
        for i in range(count - 3 * len(families)):
            out.write(">{}\nA\n".format(i))
        for i, seq in enumerate(families):
            out.write(">b{}\n{}\n>c{}\n{}{}\n".format(
                i, seq, i, seq[:34], "".join(rng.choices(alphabet, k=30))))

    return fasta


def check_local_dp(args, root):
    """Opt-in large regression. Both passes must use real owner-local DP."""
    # The prepass removes 196,608 duplicates, leaving the threshold exactly.
    fasta = wave_input(root, 50000000 + 196608)
    flags = ["--force-64bit", "-m", "2", "-r", "1", "-k", "8", "--alphabet-size", "20"]
    cpu, mpi = root / "cpu", root / "mpi"
    reference = run(args, cpu, fasta, 0.70, 0, False, flags)
    actual = run(args, mpi, fasta, 0.70, 4, False, flags + ["--mpi-shm-size", "1"])
    if reference != actual:
        raise RuntimeError("Local DP output mismatch in {}".format(root))
    rounds = check_lsh(cpu, mpi)
    log = mpi / "run.log"
    text = log.read_text(errors="replace")
    waves, tasks, passed, replay = check_dp_metrics(text, rounds, log)
    if (not tasks or not passed or replay or waves < len(rounds) or
            not re.search(r"Active shard on rank 0: \d+ of 50000000\b", text) or
            "stage=CoordinatorDP " in text):
        raise RuntimeError("Expected uncollected DP tasks on both passes in {}".format(log))
    print("Owner-local DP across both passes matches the CPU rounds, TSV and FASTA.")


def bucket_traffic(path):
    text = (path / "run.log").read_text()
    rows = re.findall(r"\[P13\] RMA (records=.*)", text)
    if len(rows) != 1:
        raise RuntimeError("Expected one transfer summary in {}".format(path))
    return {key: int(value) for key, value in re.findall(r"(\w+)=(\d+)", rows[0])}


def check_bucket_prune(args, root, database):
    """Force collisions across lengths, then reject them before any sequence fetch."""
    cpu, base, pruned = (root / ("prune-" + name) for name in ("cpu", "base", "enabled"))
    common = ["--no-2d-keying", "--no-cascade", "--fast", "-k", "8"]
    expected = run(args, cpu, database, 0.90, 0, False, common, coverage="1.0")
    # Exercise the full distributed CC path without Local CC or profiling.
    flags = common + ["--mpi-shm-size", "1", "--mpi-cache-mib", "1", "--mpi-sequence-packed"]
    for path, extra in ((base, []), (pruned, ["--mpi-bucket-prune"])):
        if run(args, path, database, 0.90, 3, False, flags + extra, coverage="1.0") != expected:
            raise RuntimeError("Bucket pruning changed CPU output in {}".format(path))
        rounds = check_rounds(cpu, path)
        if not any(re.search(r"meta_prune=[1-9]", line) for line in rounds):
            raise RuntimeError("No rejected length collisions in {}".format(path))
        if not any(re.search(r"neg_hit=[1-9]", line) for line in rounds):
            raise RuntimeError("No negative-cache hits in {}".format(path))
    before, after = bucket_traffic(base), bucket_traffic(pruned)
    if (not 0 < after["bucket_bytes"] < before["bucket_bytes"]
            or any(after[key] > before[key] for key in ("miss_length", "miss_decode", "miss_bytes"))):
        raise RuntimeError("Expected fewer bucket bytes without extra misses in {}: {} -> {}".format(
            pruned, before, after))


def check_resident_sketch(args, root, database):
    """Keep the reference partition order while streaming sketch blocks in RAM."""
    cpu, mpi = root / "streamed-cpu", root / "streamed-mpi"
    common = ["--force-64bit", "--stream-sketch-rows"]
    expected = run(args, cpu, database, 0.90, 0, False, common + ["--memory-limit", "32"], timing_parts=2)
    flags = common + ["--mpi-local-cc", "--mpi-sequence-packed", "--mpi-shm-size", "1",
                      "--mpi-group-size", "2", "--mpi-cache-mib", "1"]
    # Spill files are unlinked immediately. Check whether their directory was
    # ever created, using an existing AAStore so no FASTA conversion needs it.
    scratch = mpi / "sketch-spill"
    if run(args, mpi, database, 0.90, 3, False, flags, timing_parts=2, tmp_dir=scratch) != expected:
        raise RuntimeError("Resident sketch output differs from CPU in {}".format(mpi))
    check_lsh(cpu, mpi)
    text = (mpi / "run.log").read_text()
    if scratch.exists() or "[MPI memory]" not in text:
        raise RuntimeError("Expected resident MPI sketch blocks in {}".format(mpi))
    counts = re.search(r"Inherited edges on workers: (\d+) of (\d+)", text)
    if not counts or not 0 < int(counts[1]) <= int(counts[2]):
        raise RuntimeError("No inherited edges reached workers in {}".format(mpi))


def check_boundary_work(path, min_checked=1):
    """Count multi-hop members once, including pairs resolved before SW."""
    text = (path / "run.log").read_text()
    summary = re.findall(r"\[BoundaryCheck\] Verified (\d+).*?re-homed (\d+)", text)
    work = re.findall(r"\[MPI boundary\] checked=(\d+) length_reject=(\d+) ungapped=(\d+) "
                      r"initial_sw=(\d+) retries=(\d+) drifted=(\d+)", text)
    alignments = re.findall(r"Boundary alignments on workers: (\d+) of (\d+)", text)
    if len(summary) != 1 or len(work) != 1 or len(alignments) != 1:
        raise RuntimeError("Missing or duplicate boundary counters in {}".format(path))
    verified, rehomed = map(int, summary[0])
    checked, rejected, ungapped, initial, retries, drifted = map(int, work[0])
    workers, total = map(int, alignments[0])
    if (verified < min_checked or (verified, rehomed) != (checked, drifted)
            or checked != rejected + ungapped + initial or retries > initial
            or not rejected <= drifted <= rejected + retries
            or not 0 < workers < total or total != initial + retries):
        raise RuntimeError("Inconsistent boundary counters in {}: {} {} {}".format(
            path, summary, work, alignments))
    return rejected, ungapped, retries, drifted


def check_resident_boundary(args, root):
    """Produce more than 16,384 multi-hop pairs, crossing the former local SW cutoff."""
    rng = random.Random(913895)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    rows = []
    for family in range(100):
        ancestor = rng.choices(alphabet, k=128)
        for variant in range(10):
            seq = ancestor.copy()
            for pos in rng.sample(range(len(seq)), 24):
                seq[pos] = rng.choice(alphabet.replace(seq[pos], ""))
            sequence = "".join(seq)
            for copy in range(24):
                rows.append(">x{}_{}_{}\n{}\n".format(family, variant, copy, sequence))
    rng.shuffle(rows)
    fasta = root / "boundary.fa"
    fasta.write_text("".join(rows))
    cpu, mpi = root / "boundary-cpu", root / "boundary-mpi"
    expected = run(args, cpu, fasta, 0.50, 0, False, ["--memory-limit", "32"])
    flags = ["--mpi-shm-size", "1", "--mpi-sequence-packed", "--mpi-local-cc", "--mpi-cache-mib", "1"]
    if run(args, mpi, fasta, 0.50, 2, False, flags) != expected:
        raise RuntimeError("Resident boundary output differs from CPU in {}".format(mpi))
    check_lsh(cpu, mpi)
    check_boundary_work(mpi, min_checked=16384)
    if not re.search(r"\[MPI boundary\].*? remote_records=[1-9]\d* ", (mpi / "run.log").read_text()):
        raise RuntimeError("Partitioned boundary check did not report remote fetches")

    # Reuse the 50% cascade for direct DP with both ranks on one node.
    flags = ["--mpi-shm-size", "2", "--mpi-sequence-packed", "--mpi-local-cc",
             "--mpi-bucket-profile", "--mpi-bucket-sync-profile"]
    for enabled in (False, True):
        path = root / ("node-dp-on" if enabled else "node-dp-off")
        extra = flags + (["--mpi-node-dp"] if enabled else [])
        if run(args, path, fasta, 0.50, 2, False, extra) != expected:
            raise RuntimeError("Node DP output differs from CPU in {}".format(path))
        check_lsh(cpu, path)
        text = (path / "run.log").read_text()
        # The MPI implementation may lack unified windows, or /dev/shm
        # may be smaller than the required two bounded arenas.
        active = "node_dp_rank0_active=1" in text
        staged = re.search(r"\[P16 sync\].*?\bnode_tasks=[1-9]\d*\b", text)
        if (bool(staged) != active or (active and not enabled)
                or "across 2 MPI ranks on 1 SMP node(s)" not in text
                or "sync=1 node_dp={} node_dp_rank0_active=".format(int(enabled)) not in text):
            raise RuntimeError("Unexpected node DP activity in {}".format(path))


def check_boundary_drift(args, root):
    """Split sibling groups across three input owners, including the 16/17 cutoff."""
    rng = random.Random(913895)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    rows = []
    for family in range(36):
        kind = family % 4
        ancestor = "".join(rng.choices(alphabet, k=160 if kind == 3 else 128))
        middle = list(ancestor[:128])
        if kind == 3:
            # The middle sequence covers exactly 80% of the root. Its children fall short.
            leaf = middle[:-1]
        else:
            # Vary the middle sequence from 50% identity to well above it.
            # Two more substitutions move the borderline children below the cutoff.
            for pos in rng.sample(range(12, 116), (64, 50, 12)[kind]):
                middle[pos] = rng.choice(alphabet.replace(middle[pos], ""))
            leaf = middle.copy()
            for pos in (6, 7):
                leaf[pos] = rng.choice(alphabet.replace(leaf[pos], ""))
        copies = (16, 17, 1)[family % 3]
        for part, sequence in enumerate((ancestor, "".join(middle), "".join(leaf))):
            for copy in range((copies + 2, 1, copies)[part]):
                record = ">x{}_{}_{}\n{}\n".format(family, part, copy, sequence)
                rows.append((family % 24 + copy, record))
    fasta = root / "boundary-drift.fa"
    # Stagger families while keeping the first copy of each root ahead of its children.
    rows.sort(key=lambda row: row[0])
    fasta.write_text("".join(record for _, record in rows))
    common = ["--force-64bit"]
    flags = common + ["--mpi-shm-size", "1", "--mpi-group-size", "2", "--mpi-sequence-packed",
                      "--mpi-local-cc", "--mpi-cache-mib", "1"]
    for mode in (0, 2):
        cpu, mpi, off = (root / "drift-{}-{}".format(mode, name) for name in ("cpu", "mpi", "off"))
        expected = run(args, cpu, fasta, 0.50, 0, False, common, mode)
        if run(args, mpi, fasta, 0.50, 3, False, flags, mode) != expected:
            raise RuntimeError("Boundary reassignment differs from CPU in {}".format(mpi))
        check_lsh(cpu, mpi)
        rejected, ungapped, retries, drifted = check_boundary_work(mpi)
        if not ungapped or not retries or drifted <= rejected or (mode == 2 and not rejected):
            raise RuntimeError("Missing boundary filtering or retry coverage in {}".format(mpi))

        # At 924 records MegaHub is inactive. Disabling the check exposes the
        # original final roots and lets us count exactly which siblings moved.
        run(args, off, fasta, 0.50, 0, False, common + ["--no-boundary-check"], mode)
        before, after = (dict(line.split("\t") for line in (path / "clusters.tsv").read_text().splitlines())
                         for path in (off, mpi))
        moved = Counter(rep for member, rep in before.items() if after[member] != rep)
        if sum(moved.values()) != drifted or not {1, 16, 17}.issubset(moved.values()):
            raise RuntimeError("Expected singleton, micro and larger drift groups in {}".format(mpi))


def check_megahub(args, root):
    """Exercise both passes of MegaHub commit, including roots that must stay put."""
    rng = random.Random(913895)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    rows = []
    families = 48

    def mutate(sequence, positions):
        residues = list(sequence)
        for pos in positions:
            residues[pos] = rng.choice(alphabet.replace(residues[pos], ""))
        return "".join(residues)

    for family in range(families):
        hub = "".join(rng.choices(alphabet, k=128))
        for copy in range(28):
            rows.append(">h{}_{}\n{}\n".format(family, copy, hub))
        # Some triplets miss LSH. Their representative may follow its two
        # dependents to the hub only after both moves have been accounted for.
        for variant, changes in enumerate((38, 42, 55)):
            query = mutate(hub, rng.sample(range(len(hub)), changes))
            for copy in range(3):
                rows.append(">q{}_{}_{}\n{}\n".format(family, variant, copy, query))
        # Both g copies can reach the hub at 65% identity. The d sequence
        # can join g but falls short of the hub, pinning its representative.
        positions = rng.sample(range(len(hub)), 56)
        guard = mutate(hub, positions[:40])
        for copy in range(2):
            rows.append(">g{}_{}\n{}\n".format(family, copy, guard))
        rows.append(">d{}_0\n{}\n".format(family, mutate(guard, positions[40:])))
    rng.shuffle(rows)
    fasta = root / "megahub.fa"
    fasta.write_text("".join(rows))
    cpu = root / "megahub-cpu"
    reference = run(args, cpu, fasta, 0.65, 0, False)
    pattern = (r"\[MegaHubRehome\] Indexed (\d+) mega-hubs; re-homed (\d+) "
               r"small-cluster homologs \(banded_dp=(\d+)\)")
    summary = re.findall(pattern, (cpu / "run.log").read_text())
    if len(summary) != 1:
        raise RuntimeError("Expected one successful MegaHub pass in {}".format(cpu))
    hubs, moved, dp = map(int, summary[0])
    assignments = dict(line.split("\t") for line in (cpu / "clusters.tsv").read_text().splitlines())
    pinned = 0
    for family in range(families):
        a, b = ("g{}_{}".format(family, i) for i in range(2))
        target = assignments["d{}_0".format(family)]
        hub = assignments["h{}_0".format(family)]
        if target in (a, b) and {assignments[a], assignments[b]} == {target, hub}:
            pinned += 1
    if (hubs != families or not 0 < pinned < moved < dp or len(assignments) != len(rows)
            or any(assignments[rep] != rep for rep in assignments.values())):
        raise RuntimeError("Missing dependent or complete MegaHub groups in {}".format(cpu))
    # All non-hub families have at most three members and pass the length gate.
    # Only queries actually committed to hubs leave this population.
    remaining = sum(n for n in Counter(assignments.values()).values() if n < 16)

    for ranks in (2, 3):
        if ranks not in args.ranks:
            continue
        flags = ["--mpi-local-cc"]
        if ranks == 3:
            flags += ["--force-64bit", "--mpi-shm-size", "1", "--mpi-group-size", "2",
                      "--mpi-sequence-packed", "--mpi-cache-mib", "1"]
        mpi = root / "megahub-mpi-{}".format(ranks)
        if run(args, mpi, fasta, 0.65, ranks, False, flags) != reference:
            raise RuntimeError("MegaHub output differs from CPU in {}".format(mpi))
        check_lsh(cpu, mpi)
        text = (mpi / "run.log").read_text()
        work = re.findall(r"\[MPI MegaHub\] owners=(\d+) queries=(\d+) hubs=(\d+) candidates=(\d+) "
                          r"winners=(\d+) committed=(\d+) dp=(\d+) remote_records=(\d+) miss_bytes=(\d+)", text)
        alignments = re.findall(r"MegaHub alignments on workers: (\d+) of (\d+)", text)
        if re.findall(pattern, text) != summary or len(work) != 1 or len(alignments) != 1:
            raise RuntimeError("Missing or inconsistent distributed MegaHub summary in {}".format(mpi))
        owners, queries, indexed, candidates, winners, committed, calls, fetched, missed = map(int, work[0])
        workers, total = map(int, alignments[0])
        if ((owners, queries, indexed, committed, calls) != (ranks, len(rows), hubs, moved, dp)
                or winners - committed != pinned or candidates != remaining + moved
                or not 0 < workers < total or total != dp or winners > dp
                or (ranks == 3 and ("across 3 MPI ranks on 3 SMP node(s)" not in text
                                    or fetched != (ranks - 1) * hubs or missed))):
            raise RuntimeError("Unexpected MegaHub owner or commit counters in {}: {} {}".format(
                mpi, work, alignments))


def check_shared_roots(args, root, database):
    """Check tagged full-pass buckets, partition boundaries and cascade refresh."""
    for i, (threshold, ranks, common, mpi_flags) in enumerate([
            (0.90, 2, [], ["--mpi-replicate-input", "--mpi-parallel-buckets"]),
            (0.50, 3, ["--force-64bit", "--radix-bits", "2"], ["--mpi-shm-size", "1"])]):
        cpu = root / ("local-cc-cpu-" + str(i))
        mpi = root / ("local-cc-mpi-" + str(i))
        parts = 1 if i == 0 else 4
        expected = run(args, cpu, database, threshold, 0, False, common, timing_parts=parts)
        actual = run(args, mpi, database, threshold, ranks, False,
                     common + mpi_flags + ["--mpi-local-cc"], timing_parts=parts)
        if actual != expected:
            raise RuntimeError("Local CC output differs in {}".format(mpi))
        check_lsh(cpu, mpi)
        text = (mpi / "run.log").read_text()
        # The 700-record input is uneven over three ranks. Its full pass
        # must still carry labels. Reduced active sets need their own lookup.
        routes = re.findall(r"\[P12\] distributed sketch rows=\d+ labels=(\S+)", text)
        if (not routes or routes[0] != "in-bucket" or (i and "collision-query" not in routes[1:])
                or "[P12] epoch=" not in text or "shared window" in text):
            raise RuntimeError("Local CC was not exercised in {}".format(mpi))

        # Both transports must enable on-demand fetches and prefetching
        # without either flag being passed explicitly.
        for transport in ("rma", "packed"):
            option = "--mpi-sequence-" + transport
            path = root / ("local-cc-{}-{}".format(transport, i))
            flags = common + ["--mpi-local-cc", option, "--mpi-shm-size", "1"]
            flags += ["--mpi-bucket-overlap"] if ranks == 2 else ["--mpi-cache-mib", "1"]
            if run(args, path, database, threshold, ranks, False, flags, timing_parts=parts) != expected:
                raise RuntimeError("Remote sequence output differs from CPU in {}".format(path))
            check_rounds(cpu, path)
            text = (path / "run.log").read_text()
            records = re.findall(r"\[P13\] RMA records=(\d+)", text)
            required = ("(partitioned input)", "on_demand=1", "[P12] epoch=", "[P13] sequence RMA")
            if not all(marker in text for marker in required) or len(records) != 1 or not int(records[0]):
                raise RuntimeError("Missing remote transfers with Local CC in {}".format(path))
            if bool(re.search(r"\bpacked_requests=[1-9]", text)) != (transport == "packed"):
                raise RuntimeError("Unexpected sequence transport in {}".format(path))
            if any(marker in text for marker in ("rank 0 replica", "[MPI] Sequence cache: file",
                                                 "[MPI] Input replica:", "[MPI] Replica ready:")):
                raise RuntimeError("Unexpected file cache or input replica in {}".format(path))
            if i == 0 and 4 in args.ranks:
                mixed = root / ("local-cc-{}-shared".format(transport))
                flags = ["--mpi-local-cc", option, "--mpi-shm-size", "2"]
                if run(args, mixed, database, threshold, 4, False, flags) != expected:
                    raise RuntimeError("Mixed shared/remote output differs from CPU in {}".format(mixed))
                check_rounds(cpu, mixed)

        # Each rank can request from two owners. Check both default windows
        # and one batch per window on the partitioned 64-bit cascade.
        rotated = root / ("local-cc-rotate-" + str(i))
        flags = common + ["--mpi-local-cc", "--mpi-sequence-packed", "--mpi-shm-size", "1",
                          "--mpi-bucket-rotate", "--mpi-parallel-buckets", "--mpi-bucket-overlap"]
        if i:
            flags += ["--mpi-bucket-window-batches", "1"]
        if run(args, rotated, database, threshold, 3, False, flags, timing_parts=parts) != expected:
            raise RuntimeError("Rotated sequence requests changed CPU output in {}".format(rotated))
        check_rounds(cpu, rotated)
        text = (rotated / "run.log").read_text()
        if ("window_batches={} rotate=1".format(1 if i else 8) not in text
                or not re.search(r"\bbucket_records=[1-9]", text)):
            raise RuntimeError("Expected rotated remote bucket fetches in {}".format(rotated))

        pruned = root / ("local-cc-prune-" + str(i))
        flags += ["--mpi-bucket-prune", "--mpi-bucket-profile", "--mpi-bucket-sync-profile"]
        if run(args, pruned, database, threshold, 3, False, flags, timing_parts=parts) != expected:
            raise RuntimeError("Pruned sequence requests changed CPU output in {}".format(pruned))
        check_rounds(cpu, pruned)
        text = (pruned / "run.log").read_text()
        if "window_batches={} rotate=1 prune=1 sync=1".format(1 if i else 8) not in text:
            raise RuntimeError("Missing bucket pruning or synchronization profile in {}".format(pruned))

        # Check the distributed Set Cover candidate index in parallel scan mode.
        scanned = root / ("local-cc-scan-" + str(i))
        if run(args, scanned, database, threshold, 3, False, flags + ["--mpi-basin-parallel-scan"],
               timing_parts=parts) != expected:
            raise RuntimeError("Distributed scan output differs from CPU in {}".format(scanned))
        check_rounds(cpu, scanned)


def check_multi_wave(args, root):
    """Exercise both final-pass policies at the 5M-row root cache threshold."""
    fasta = wave_input(root, 5000000)
    flags = ["--no-cascade", "--no-final-cluster", "-m", "2", "-k", "8", "--alphabet-size", "20"]
    cpu, mpi = root / "cpu", root / "mpi"
    reference = run(args, cpu, fasta, 0.70, 0, False, flags)
    actual = run(args, mpi, fasta, 0.70, 2, False,
                 flags + ["--mpi-shm-size", "1", "--mpi-cc-delta-mib", "1"])
    if reference != actual:
        raise RuntimeError("Multi-wave output mismatch in {}".format(root))
    rounds = check_lsh(cpu, mpi)
    if check_cc_delta(mpi, 4, 1) != ["full", "delta"]:
        raise RuntimeError("Missing dense to sparse CC transition in {}".format(root))
    if (len(rounds) != 2 or any(int(re.search(r"buckets=(\d+)", r)[1]) < 32768 for r in rounds)
            or not re.search(r"neg_hit=[1-9]", rounds[1])):
        raise RuntimeError("Multi-wave cache path not exercised in {}".format(root))
    log = mpi / "run.log"
    _, tasks, _, replay = check_dp_metrics(log.read_text(), rounds, log)
    if tasks or not replay:
        raise RuntimeError("Expected layout-sensitive replay at 70% identity in {}".format(log))
    local = root / "multi-wave-local"
    if reference != run(args, local, fasta, 0.70, 3, False, flags + ["--mpi-local-cc"]):
        raise RuntimeError("Multi-wave local CC output mismatch in {}".format(root))
    check_rounds(cpu, local)

    # At 50% the root cache can consume distributed DP failures. Exercise
    # the same cached waves with empty input owners for most active pairs.
    cpu, mpi = root / "cpu-50", root / "mpi-50"
    reference = run(args, cpu, fasta, 0.50, 0, False, flags)
    if reference != run(args, mpi, fasta, 0.50, 3, False,
                        flags + ["--mpi-local-cc", "--mpi-shm-size", "1"]):
        raise RuntimeError("Owner-local multi-wave output mismatch in {}".format(mpi))
    rounds = check_lsh(cpu, mpi)
    log = mpi / "run.log"
    waves, tasks, _, replay = check_dp_metrics(log.read_text(), rounds, log)
    if (len(rounds) != 2 or waves != 8 or not tasks or replay or
            not re.search(r"neg_hit=[1-9]", rounds[1])):
        raise RuntimeError("Missing owner-local waves or cache hits at 50% identity in {}".format(log))
    print("Multi-wave counts, TSV and representative FASTA match the CPU reference.")

    balanced = root / "mpi-50-static"
    static = ["--mpi-local-cc", "--mpi-shm-size", "1", "--mpi-static-buckets",
              "--mpi-sequence-packed", "--mpi-bucket-profile", "--mpi-bucket-sync-profile"]
    if reference != run(args, balanced, fasta, 0.50, 3, False, flags + static):
        raise RuntimeError("Static multi-wave output mismatch in {}".format(balanced))
    check_lsh(cpu, balanced)
    records = [dict(re.findall(r"(\w+)=(\S+)", line))
               for line in (balanced / "run.log").read_text().splitlines() if "[P16 sync]" in line]
    if len(records) != 24 or not any(int(x["static_before"]) for x in records):
        raise RuntimeError("Expected eight static wave plans on three ranks")
    for step in range(8):
        wave = [x for x in records if int(x["step"]) == step]
        if (len(wave) != 3 or any(int(x["static_bytes"]) > 1 << 20 for x in wave)
                or any(sum(int(x[a]) - int(x[b]) for x in wave) for a, b in
                       (("static_sent", "static_received"), ("static_before", "static_after")))):
            raise RuntimeError("Static wave accounting mismatch at step {}".format(step))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", help="Separate CPU reference (defaults to --mpi without mpirun)")
    parser.add_argument("--mpi", required=True, help="MPI-enabled yclust executable")
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--mpirun-args", default="", help="Extra launcher flags, shell quoted")
    parser.add_argument("--threads", type=int, default=2, help="Threads per process")
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2, 3, 4],
                        help="Rank counts. Both one-rank controls always run.")
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.90, 0.70, 0.50, 0.40])
    parser.add_argument("--fasta", type=Path, help="Use this FASTA instead of the fixture")
    parser.add_argument("--output", type=Path, help="Keep each run in a new directory here")
    large = parser.add_mutually_exclusive_group()
    large.add_argument("--local-dp-only", action="store_true",
                       help="Run only the 50M active-row, four-rank owner-local DP regression")
    large.add_argument("--multi-wave-only", action="store_true",
                        help="Run only the 5M-row, two-rank cache parity test")
    args = parser.parse_args()
    if not args.cpu:
        args.cpu = args.mpi
    if args.threads < 1 or min(args.ranks) < 1:
        parser.error("Threads and ranks must be positive")
    if not all(0.4 <= s <= 1 for s in args.thresholds):
        parser.error("Thresholds must be between 0.4 and 1")
    if args.fasta and not args.fasta.is_file():
        parser.error("Expected a FASTA file")
    if (args.multi_wave_only or args.local_dp_only) and args.fasta:
        parser.error("Large regressions require their synthetic FASTA")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="yclust-parity-",
                                dir=str(args.output) if args.output else None)).resolve()
    print("Run directory:", root, flush=True)
    if args.multi_wave_only or args.local_dp_only:
        (check_local_dp if args.local_dp_only else check_multi_wave)(args, root)
        if not args.output:
            shutil.rmtree(str(root))
        return
    if args.fasta:
        fasta = args.fasta.resolve()
    else:
        fasta = root / "input.fa"
        fixture(fasta)
    cases = [("cpu", 0, False), ("np1", 1, False), ("np1-forced", 1, True)]
    cases.extend(("np{}".format(n), n, False) for n in sorted(set(args.ranks)) if n > 1)
    differences = []
    for index, threshold in enumerate(args.thresholds):
        for name, ranks, forced in cases:
            label = "{}-s{}-{}".format(index, threshold, name)
            hashes = run(args, root / label, fasta, threshold, ranks, forced)
            if not ranks:
                reference = hashes
                cpu_path = root / label
            elif ranks > 1 and not args.fasta:
                check_lsh(cpu_path, root / label)
            else:
                # A caller-supplied input can have no collision buckets or
                # bypass LSH altogether. Compare every round that did run.
                check_rounds(cpu_path, root / label, require_rounds=False)
            print(label, "TSV", hashes[0], "FASTA", hashes[1], flush=True)
            for ext, actual, expected in zip(("TSV", "FASTA"), hashes, reference):
                if actual != expected:
                    differences.append("{} {}".format(label, ext))
    if differences:
        raise SystemExit("Byte mismatches: {}\nRetained {}".format(", ".join(differences), root))
    if not args.fasta:
        check_component_flags(args, root, fasta)
        check_bucket_prune(args, root, root / "input.aastore")
        check_resident_sketch(args, root, root / "input.aastore")
        check_shared_roots(args, root, root / "input.aastore")
        check_basin_execution(args, root, fasta)
        if 2 in args.ranks or 3 in args.ranks:
            check_megahub(args, root)
        if 3 in args.ranks:
            check_boundary_drift(args, root)
            check_push_cascade(args, root, fasta)
        if 2 in args.ranks:
            check_resident_boundary(args, root)
            check_basin_weights(args, root, fasta)
            check_parallel_scan(args, root)
            check_cache_modes(args, root)
            check_large_basins(args, root, True)
            check_large_basins(args, root, False)
            check_options(args, root, fasta)
            check_input_order(args, root, fasta)
    print("All TSV and representative FASTA hashes match the CPU reference.")
    if not args.output:
        shutil.rmtree(str(root))


if __name__ == "__main__":
    main()
