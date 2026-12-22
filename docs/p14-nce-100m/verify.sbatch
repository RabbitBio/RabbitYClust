#!/bin/bash
#SBATCH --job-name=ycp14-check
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --no-requeue
#SBATCH --time=00:20:00
#SBATCH --output=check-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
export LC_ALL=C
check_run() {
    local tag=$1
    test -f "runs/$tag/FINISHED"
    echo "Checking $tag $(date -Is)"
    python3 -u src/tools/p12/verify.py omp-reference "runs/$tag" --csv "runs/$tag/cc.csv" \
        > "runs/$tag/parity.log"
    diff -u <(head -n 3 reference-parity.log) <(head -n 3 "runs/$tag/parity.log")
    echo "Verified $tag $(date -Is)"
}
if [[ ${1:-} == --scan12 ]]; then
    for nodes in 1 2; do
        test -f "runs/DONE-$nodes"
        check_run "scan$nodes" &
        pids[$nodes]=$!
    done
    status=0
    for nodes in 1 2; do
        if wait "${pids[$nodes]}"; then
            touch "runs/PARITY-$nodes"
        else
            status=1
        fi
    done
    date -Is
    exit "$status"
fi
for nodes in 4 8; do
    test -f "runs/DONE-$nodes"
    pids=()
    for mode in base scan prof-scan prof-base; do
        check_run "$mode$nodes" &
        pids+=($!)
    done
    status=0
    for pid in "${pids[@]}"; do wait "$pid" || status=1; done
    test "$status" = 0
    touch "runs/PARITY-$nodes"
done
date -Is
