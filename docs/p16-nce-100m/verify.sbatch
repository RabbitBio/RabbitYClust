#!/bin/bash
#SBATCH --job-name=ycp16-check
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --no-requeue
#SBATCH --time=00:20:00
#SBATCH --output=check-%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
export LC_ALL=C
test -f runs/DONE-8
check_run() {
    local out="runs/$1"
    test -f "$out/FINISHED"
    echo "Checking $1 $(date -Is)"
    python3 -Bu src/tools/p15/verify_shards.py omp-reference "$out" --csv "$out/cc.csv" \
        > "$out/parity.log" 2> "$out/parts.log" || { tail -n 20 "$out/parts.log"; exit 1; }
    cat "$out/parity.log"
    if [[ -f reference-parity.log ]]; then
        diff -u <(head -n 3 reference-parity.log) <(head -n 3 "$out/parity.log")
    fi
    touch "$out/PARITY"
    echo "Verified $1 $(date -Is)"
}
# Read the four pairs of shard streams concurrently after releasing all benchmark nodes.
pids=()
for mode in base small rotate both; do
    check_run "$mode" &
    pids+=($!)
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
test "$status" -eq 0
touch runs/PARITY-8
date -Is
