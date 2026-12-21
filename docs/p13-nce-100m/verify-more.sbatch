#!/bin/bash
#SBATCH --job-name=ycp13-check
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --time=00:15:00
#SBATCH --output=check-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
export LC_ALL=C
CASE="$PWD/runs"
for nodes in 4 8; do
    test -f "$CASE/DONE-$nodes"
    echo "Checking mpi$nodes $(date -Is)"
    python3 -u src/tools/p12/verify.py "$CASE/omp" "$CASE/mpi$nodes" --csv "$CASE/mpi$nodes-cc.csv" \
        | tee "$CASE/mpi$nodes-parity.log"
    # Compare against both original runs as well as the current OMP files.
    for baseline in 1 2; do
        diff -u <(head -n 3 "$CASE/mpi$baseline-parity.log") <(head -n 3 "$CASE/mpi$nodes-parity.log")
    done
    touch "$CASE/PARITY-$nodes"
done
date -Is
