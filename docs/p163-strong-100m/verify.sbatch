#!/bin/bash
#SBATCH --job-name=ycs-check
#SBATCH --partition=v5_192
#SBATCH -N1 -n1 -c4
#SBATCH --no-requeue
#SBATCH --time=00:20:00
#SBATCH --output=verify-%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
export LC_ALL=C
date -Is
test -f runs/omp/FINISHED
verify_run() {
    local nodes=$1 out="runs/n$1"
    test -f "$out/FINISHED"
    echo "Checking n$nodes $(date -Is)"
    python3 -Bu src/tools/p15/verify_shards.py runs/omp "$out" --csv "$out/cc.csv" \
        > "$out/parity.log" 2> "$out/parts.log" || { tail -12 "$out/parts.log"; exit 1; }
    test "$(wc -l < "$out/parts.log")" -eq "$((2*nodes))"
    diff -u <(head -n 3 reference-parity.log) <(head -n 3 "$out/parity.log")
    touch "$out/PARITY"
    echo "Verified n$nodes $(date -Is)"
}
pids=()
for n in 1 2 4 8; do
    verify_run "$n" &
    pids+=($!)
done
status=0
for p in "${pids[@]}"; do wait "$p" || status=1; done
test "$status" -eq 0
for n in 1 2 4 8; do
    echo "n$n"
    cat "runs/n$n/parity.log"
done
touch runs/PARITY
date -Is
