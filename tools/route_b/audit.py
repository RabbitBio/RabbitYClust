"""Score a native RabbitYClust TSV against the frozen NR 1M S0 all-pairs caches."""
import argparse
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path


BENCH = Path.home() / "nr_latest_202612/s40_bench"
AUDITOR = BENCH / "paper_v1_fHe6Cg/auditcode-build/yclust_audit"
FASTA = Path("/home/user_home/protein/test_cdhit/1m_nr.fa")
N = 1_000_000

# Frozen paper_v1_fHe6Cg/S0/{initial.sha256,nr_1m.csv}. Each row holds
# cache digest, directed SW positives, queries with positives, first-band positives.
AUDITOR_SHA = "e9515ccd31a888c9128059b3b2be07ae771e17cf6aedee7906b9a6d03382d117"
FASTA_SHA = "9d07e42bd7ec502d8640bc0369a38119c79823fb89b997dea50b42671006fcbc"
REFERENCE = {
    90: ("79d8d236c0f786f1f158d024335840f7e8a83363876f4973d2795fd0bbaafbe2", 1265441, 122902, 394358),
    70: ("e8003ad50492d297c2db1a8828530b7ca80f0afc2d560db2d0a059fb8c996997", 9408632, 281555, 2967645),
    50: ("6a044f6bca03b338dd1878c2f1a4493f7925b2168d2144ebc5ff36fc21d4f2ac", 16557563, 498996, 4079047),
    40: ("ca7d1b18a697f11079dc8d93aedc9d58d3dbf75f05c099e6c8856680bdd20a51", 26894629, 612267, 11524217),
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def parse(log, threshold):
    def fields(pattern):
        match = re.search(pattern, log, re.MULTILINE)
        if not match:
            raise ValueError(f"Unexpected auditor output for {pattern!r}, see audit.log")
        return match.groups()

    n = int(fields(r"^Sequences \(N\)\s*:\s*(\d+)")[0])
    clusters = int(fields(r"^Total Clusters\s*:\s*(\d+)")[0])
    passed, assigned = map(int, fields(
        r"^Member->Rep Purity\s*:\s*[\d.]+% \((\d+)/(\d+), .*from all-pairs cache\)"
    ))
    hits, pairs, queries = map(int, fields(
        r"^Pairwise SW Recall\s*:\s*[\d.]+% \((\d+)/(\d+) across (\d+)"
    ))
    macro, valid = fields(r"^Macro Query SW Recall\s*:\s*([\d.]+)% \(across (\d+)")
    # Boundary recall is the first of five equal-width identity bands above s.
    label, bh, bt = fields(
        r"^RecallByIdentityBand\s*:\s*(\[[^=]+\])=[\d.]+%\((\d+)/(\d+)\)"
    )
    bh, bt, valid = int(bh), int(bt), int(valid)
    if n != N or queries != N or assigned != N - clusters or not 0 <= passed <= assigned:
        raise ValueError("Incomplete S0 assignments or queries, see audit.log")
    if (pairs, valid, bt) != REFERENCE[threshold][1:] or not (0 <= bh <= bt and bh <= hits <= pairs):
        raise ValueError("Invalid recall counts for S0, see audit.log")
    return dict(
        sample="S0", threshold=threshold, queries=queries, clusters=clusters,
        passed=passed, assigned=assigned, violations=assigned - passed,
        purity_pct=100 * passed / assigned if assigned else None,
        hits=hits, pairs=pairs, pairwise_pct=100 * hits / pairs,
        valid=valid, macro_pct=float(macro),
        band_label=label, band_hits=bh, band_total=bt, band_pct=100 * bh / bt,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", type=Path, required=True)
    parser.add_argument("--threshold", type=int, choices=REFERENCE, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--fasta", type=Path, default=FASTA, help="Byte-identical S0 FASTA copy")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    s = args.threshold
    cache = BENCH / f"linclust2_eval/gt_1m_s{s}_allpairs.bin"
    args.out.mkdir(exist_ok=True, parents=True)
    for path, expected in [(AUDITOR, AUDITOR_SHA), (args.fasta, FASTA_SHA), (cache, REFERENCE[s][0])]:
        if digest(path) != expected:
            raise ValueError(f"S0 SHA-256 mismatch for {path}")
    tsv_sha = digest(args.tsv)
    # Native cache-only mode also verifies unique members and self-rooted representatives.
    cmd = [
        str(AUDITOR), "-i", str(args.fasta.resolve()), "-c", str(args.tsv.resolve()),
        "--format", "yclust", "-s", f"0.{s}", "--cov", "0.80", "--cov-mode", "0",
        "-t", str(args.threads), "--no-gpu", "--no-progress", "--gt-cache-only",
        "--gt-cache", str(cache), "--recall-queries", str(N), "--purity-samples", str(N),
    ]
    log = args.out / "audit.log"
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=str(args.threads), LC_ALL="C")
    with log.open("w") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, env=env, check=True)
    metrics = parse(log.read_text(), s)
    metrics.update(tsv_sha256=tsv_sha, fasta_sha256=FASTA_SHA, cache_sha256=REFERENCE[s][0],
                   auditor_sha256=AUDITOR_SHA, command=cmd)
    tmp = args.out / "metrics.json.tmp"
    tmp.write_text(json.dumps(metrics, indent=2) + "\n")
    tmp.replace(args.out / "metrics.json")


if __name__ == "__main__":
    main()
