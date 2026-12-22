#!/usr/bin/env python3
"""Build the NC-E 100M benchmark archive without copying sequence data or outputs."""

import csv
from pathlib import Path
import re


ROOT = Path("receipt")
ROOT.mkdir(exist_ok=True)


def copy(src, dest=None):
    text = src.read_text().replace(str(Path.cwd()), "$PWD")
    dest = dest or ROOT / src
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("\n".join(line.rstrip() for line in text.splitlines()).rstrip() + "\n")


def write(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def attributes(raw):
    return {k.strip(): v.strip() for k, v in re.findall(r"^([^:\n]+): *(.*)$", raw, re.M)}


def require(test, key):
    if not test:
        raise ValueError(f"Unexpected or missing data for {key}")


def placement(folder, nodes):
    omp = folder.name == "omp"
    check = Path("runs") / ("nodes-" + folder.name)
    hosts = (folder / "hosts.txt").read_text().split()
    require(len(set(hosts)) == len(hosts) == nodes, folder)
    cpus, used, hardware = {}, {}, []
    for host in hosts:
        raw = (check / f"node-{host}.txt").read_text()
        info = attributes(raw)
        require((check / f"check-{host}.txt").read_bytes() == Path("db.sha256").read_bytes(), host)
        keys = ["Model name", "Stepping", "Socket(s)", "Core(s) per socket", "Thread(s) per core",
                "L3 cache", "NUMA node(s)"]
        values = [info[k] for k in keys]
        require("Platinum 8163 " in values[0] and values[1:] == [
            "4", "2", "24", "1", "33792K", "2"], host)
        # Some adapters also list an inactive second port. Check each port separately.
        require(re.findall(r"^hca_id:\s*(\S+)", raw, re.M) == ["mlx4_0"], host)
        ports = re.findall(r"state:\s*(PORT_\w+) \(\d+\)\s+link_layer:\s*(\S+)", raw)
        active = [layer for state, layer in ports if state == "PORT_ACTIVE"]
        require(active == ["InfiniBand"], host)
        hardware.append([folder.name, host] + values + [info["hca_id"], len(active), len(ports) - len(active),
                                                       active[0], "OK"])
        topology = (check / f"cpus-{host}.csv").read_text().splitlines()
        cpus[host] = {cpu: node for cpu, socket, core, node in csv.reader(
            line for line in topology if not line.startswith("#"))}
        used[host] = set()

    ranks = []
    for i in range(1 if omp else nodes * 2):
        rank = dict(re.findall(r"(\w+)=(\S+)", (folder / f"rank-{i}.txt").read_text()))
        numa = attributes((folder / f"memory-{i}.txt").read_text())
        usage = (folder / f"usage-{i}.txt").read_text().split()
        host = rank["host"]
        bound = set(numa["physcpubind"].split())
        domains = {"0", "1"} if omp else {str(i % 2)}
        require(len(usage) == 4 and int(rank["rank"]) == i and int(rank["local"]) == i % 2, folder)
        require(numa["policy"] == ("interleave" if omp else "bind"), host)
        require(set(numa["membind"].split()) == domains and bound.isdisjoint(used[host]), host)
        require(int(rank["threads"]) == len(bound) == (48 if omp else 24), host)
        require(bound == {cpu for cpu, node in cpus[host].items() if node in domains}, host)
        used[host].update(bound)
        ranks.append([rank[k] for k in ("rank", "host", "local", "threads", "cpus")] +
                     [numa["physcpubind"], numa["membind"]] + usage)
    require(all(len(ids) == 48 for ids in used.values()), folder)
    write(ROOT / folder / "placement.csv",
          "rank host local threads cpus physcpubind membind wall_s rss_kib user_s sys_s", ranks)
    return hardware


def main():
    require(Path("runs/PARITY").is_file(), "output verification")
    for name in ["source.sha256", "binary.sha256", "accounting.txt", "db.sha256", "ids.txt", "verify.id"]:
        copy(Path(name))
    for pattern in ["bench-*.log", "build-[0-9]*.log", "verify-*.log", "space-*.log"]:
        for src in Path(".").glob(pattern):
            copy(src)
    hardware = []
    for tag in ["omp", "n1", "n2", "n4", "n8"]:
        folder = Path("runs") / tag
        require((folder / "FINISHED").is_file(), folder)
        for name in ["run.log", "command.txt", "time.txt", "hosts.txt"]:
            copy(folder / name)
        nodes = 1 if tag == "omp" else int(tag[1:])
        hardware.extend(placement(folder, nodes))
        if tag == "omp":
            continue
        require((folder / "PARITY").is_file(), folder)
        for name in ["parts.log", "parity.log", "cc.csv"]:
            copy(folder / name)
        for name, fmt in [("out.tsv", "tsv"), ("reps.fa", "fasta")]:
            src = folder / name / "manifest.txt"
            require(src.read_text().splitlines()[2] == f"num_parts {nodes}", src)
            copy(src, ROOT / folder / f"{fmt}-manifest.txt")
    write(ROOT / "runs/hardware.csv", "run host model stepping sockets cores_per_socket threads_per_core "
          "l3_cache numa_domains hca active_ports inactive_ports link_layer input_hashes", hardware)


if __name__ == "__main__":
    main()
