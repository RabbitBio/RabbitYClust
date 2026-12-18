"""Break down the change in S0 pairwise hits by true query degree."""
import argparse
import csv
import json
from pathlib import Path
import struct

import numpy as np
from audit import BENCH, FASTA, FASTA_SHA, N, REFERENCE, digest


def assignments(run, ids, scores):
    tsv = run / "out.tsv"
    assert digest(tsv) == scores["tsv_sha256"]
    reps = np.zeros(N, dtype=np.uint32)
    with tsv.open("rb") as f:
        for i, line in enumerate(f):
            member, rep = line.rstrip().split(b"\t")
            if ids[member] != i:
                raise ValueError(f"Unexpected FASTA order at {member!r}")
            reps[i] = ids[rep]
    assert i+1 == N and np.array_equal(reps[reps], reps)
    return reps


def analyze(s, ids):
    path = BENCH / f"linclust2_eval/gt_1m_s{s}_allpairs.bin"
    sha, positives, valid, _ = REFERENCE[s]
    assert digest(path) == sha
    with path.open("rb") as f:
        header = struct.unpack("<QIffiIQQ", f.read(44))
    assert header[0] == 0x5943475456310001 and header[1] == N
    assert header[4:] == (0,N,N,positives) and abs(header[2]-s/100) < 1e-6
    order = np.memmap(path, mode="r", dtype="<u4", offset=44, shape=N)
    assert np.array_equal(np.sort(order), np.arange(N))
    pairs = np.memmap(path, mode="r", dtype=[("q","<u4"),("t","<u4"),("id","<f4")], offset=44+4*N)
    assert len(pairs) == positives
    degree = np.bincount(pairs["q"], minlength=N)
    assert np.count_nonzero(degree) == valid
    # Exactly ceil(1%) of queries with positives. Break ties by input ID.
    by_degree = np.lexsort((order,-degree))
    high = np.zeros(N,dtype=bool)
    high[by_degree[:(valid+99)//100]] = True
    rest = (degree>0) & ~high
    for variant, w in (("1",1),("2",2),("4",4),("8",4),("all",4)):
        run = Path("runs") / f"n1_s{s}_b{variant}_t36_w{w}"
        scores = json.loads((run/"metrics.json").read_text())
        reps = assignments(run, ids, scores)
        hits = np.zeros(N, dtype=np.int64)
        for off in range(0, positives, 1_000_000):
            block = pairs[off:off+1_000_000]
            q = block["q"]
            ok = reps[order[q]] == reps[block["t"]]
            hits += np.bincount(q[ok], minlength=N)
        assert hits.sum() == scores["hits"]
        macro = 100*np.mean(hits[degree>0] / degree[degree>0])
        assert abs(macro-scores["macro_pct"]) < .00051, (macro,scores["macro_pct"])
        if variant == "1":
            baseline = hits
        for label, mask in (("top1pct", high), ("rest", rest)):
            delta = hits[mask]-baseline[mask]
            yield dict(s=s, variant={"1":"A","all":"B-All"}.get(variant, "B"+variant),
                       group=label, queries=mask.sum(), min_degree=degree[mask].min(),
                       pairs=degree[mask].sum(), hits=hits[mask].sum(),
                       hit_delta=delta.sum(), query_wins=(delta>0).sum(), query_losses=(delta<0).sum(),
                       pair_contribution_pp=100*delta.sum()/positives,
                       macro_contribution_pp=100*np.sum(delta/degree[mask])/valid)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("threshold", type=int, choices=REFERENCE, nargs="+")
    args = parser.parse_args()
    assert digest(FASTA) == FASTA_SHA
    with FASTA.open("rb") as f:
        ids = {key:i for i,key in enumerate(line[1:].split()[0] for line in f if line.startswith(b">"))}
    assert len(ids)==N
    rows = [row for s in args.threshold for row in analyze(s,ids)]
    dst = Path("report/degree.csv")
    dst.parent.mkdir(exist_ok=True)
    with dst.open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
