#!/usr/bin/env python3
"""Check complete --mpi-cache-profile logs and summarize stage traffic."""

import argparse
import csv
import re
import statistics
import sys
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_profile(path):
    """Merge the complete rank-by-stage traffic and sequence access records."""
    text = path.read_text(errors="replace")
    sizes = re.findall(r"MPI Summary \((\d+) ranks", text)
    require(len(sizes) == 1 and "Total Wall Time" in text, "expected one completed MPI run")
    nranks = int(sizes[0])
    traffic, cache, summary = {}, {}, {}
    for line in text.splitlines():
        if not line.startswith(("[MPI traffic] ", "[MPI cache] ", "[MPI metrics] stage=")):
            continue
        label = line.split()[1]
        fields = dict(token.split("=", 1) for token in line.split()[2:])
        stage = fields.pop("stage")
        if label == "metrics]":
            summary[stage] = fields
            continue
        key = (stage, int(fields.pop("rank")))
        records = cache if label == "cache]" else traffic
        require(key not in records, "duplicate row for {}".format(key))
        row = {k: (float(v) if k.endswith("_s") else int(v)) for k, v in fields.items()}
        require(all(v >= 0 for v in row.values()), "negative or invalid counter")
        records[key] = row
    require(traffic, "missing --mpi-cache-profile records")
    require(cache.keys() == traffic.keys(), "missing cache or traffic record")
    stages = list(dict.fromkeys(k[0] for k in traffic))
    require(set(summary) <= set(stages), "missing stage")
    require(len(traffic) == nranks * len(stages), "incomplete traffic table")
    results = {}
    for stage in stages:
        rows = []
        for rank in range(nranks):
            key = (stage, rank)
            row = dict(traffic[key], **cache[key])
            require(row["route_sent_bytes"] <= row["sent_bytes"] and
                    row["route_recv_bytes"] <= row["recv_bytes"], "inconsistent route payload")
            size, nmsg = row["max_route_message_bytes"], row["route_messages"]
            require((size == 0) == (nmsg == 0) and size <= row["route_sent_bytes"] <= size*nmsg,
                    "inconsistent message sizes")
            require(row["file_decodes"] <= row["remote_decodes"] <= row["decode_calls"] - row["shared_decodes"]
                    and row["file_lengths"] <= row["remote_lengths"] <= row["length_calls"] - row["shared_lengths"]
                    and row["fetched"] <= row["unique"] <= row["requested"]
                    and row["file_bytes"] <= row["remote_bytes"], "inconsistent sequence counts")
            for k in ("hits", "fills", "bytes"):
                require(row["index_"+k] <= row["page_"+k], "inconsistent index counts")
            rows.append(row)
        results[stage] = rows
        for name in ("sent_bytes", "recv_bytes", "work"):
            expected = int(summary.get(stage, {}).get(name, 0))
            require(sum(r[name] for r in rows) == expected, stage+" "+name+" total differs")
        require(sum(r["route_sent_bytes"] - r["route_recv_bytes"] for r in rows) == 0,
                stage+" route totals differ")
    # Both transports count retained batches. Individual RMA misses are
    # sequence accesses and do not contribute to the prefetch totals.
    prefetch = (r"\[P13\] RMA records=(\d+) packed_bytes=(\d+)" if "[P13] sequence RMA " in text
                else r"Sequence prefetch: records=(\d+), packed bytes=(\d+)")
    for pattern, fields in [(r"total fills=(\d+), total bytes read=(\d+)", ("page_fills", "page_bytes")),
                            (prefetch, ("fetched", "fetched_bytes"))]:
        match = re.search(pattern, text)
        expected = tuple(map(int, match.groups())) if match else (0, 0)
        require(tuple(sum(r[k] for r in cache.values()) for k in fields) == expected,
                "inconsistent totals for {}".format(fields))
    return results


def summarize(rows):
    def total(key):
        return sum(r.get(key, 0) for r in rows)

    def percent(n, d):
        return round(100*n/d, 4) if d else None

    # An ordinal used on two ranks counts once on each, not once globally.
    result = {("sum_rank_"+k if k.startswith("est_") else k): total(k) for k in rows[0] if k not in
              ("elapsed_s", "mpi_s", "peak_rss_kib", "max_route_message_bytes")}
    for field in ("elapsed_s", "mpi_s", "sent_bytes", "recv_bytes", "peak_rss_kib", "page_bytes"):
        values = [row.get(field, 0) for row in rows]
        result["max_"+field] = max(values)
        result["median_"+field] = statistics.median(values)
    result["largest_route_message"] = max(r["max_route_message_bytes"] for r in rows)
    messages = total("route_messages")
    result["mean_route_bytes"] = round(total("route_sent_bytes")/messages, 2) if messages else None
    result["hit_pct"] = percent(total("page_hits"), total("page_hits")+total("page_fills"))
    hits = total("page_hits") - total("index_hits")
    result["payload_hit_pct"] = percent(hits, hits+total("page_fills")-total("index_fills"))
    result["batch_duplicate_pct"] = percent(total("requested")-total("unique"), total("requested"))
    result["file_decode_pct"] = percent(total("file_decodes"), total("remote_decodes"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", type=Path, nargs="+")
    parser.add_argument("--ranks", action="store_true", help="retain individual ranks for each stage")
    args = parser.parse_args()
    writer = None
    for path in args.logs:
        try:
            for stage, rows in read_profile(path).items():
                for rank, record in enumerate(rows if args.ranks else [summarize(rows)]):
                    row = dict(log=str(path), stage=stage, rank=rank if args.ranks else "all", **record)
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, list(row), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
        except (KeyError, ValueError, OSError) as exc:
            parser.error("{}: {}".format(path, exc))


if __name__ == "__main__":
    main()
