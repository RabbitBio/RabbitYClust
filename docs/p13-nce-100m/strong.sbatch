#!/bin/bash
#SBATCH --partition=v5_192
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --no-requeue
#SBATCH --output=bench-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source ./env.sh
export LC_ALL=C I_MPI_DEBUG=3 I_MPI_PIN=0 OMP_DISPLAY_ENV=TRUE
nodes=$SLURM_JOB_NUM_NODES
case "$nodes" in 1|2|4|8) ;; *) exit 2 ;; esac
export CASE="$PWD/runs"
if (( nodes > 2 )); then
    test -s "$CASE/omp/reps.fa" && test -s "$CASE/omp/out.tsv" || exit 3
    test -f "$CASE/DONE-$((nodes/2))"
fi
mkdir -p "$CASE" "$CASE/nodes-$nodes"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$CASE/hosts-$nodes.txt"
test "$(sort -u "$CASE/hosts-$nodes.txt" | wc -l)" = "$nodes"
echo "job=$SLURM_JOB_ID hosts=$SLURM_JOB_NODELIST cpus=$SLURM_JOB_CPUS_PER_NODE"
date -Is
sha256sum -c binary.sha256
(cd src;sha256sum --quiet -c ../source.sha256)
CASE="$CASE/nodes-$nodes" srun --mpi=none --exact --kill-on-bad-exit=1 -N "$nodes" -n "$nodes" \
    --ntasks-per-node=1 -c48 --cpu-bind=none bash "$PWD/check-node.sh"
bash run.sh mpi "$nodes"
if (( nodes > 2 )); then
    # Compare all round counters before releasing the next allocation.
    # Separate bytewise verification avoids idling 4 or 8 nodes on serial I/O.
    for mode in omp "mpi$nodes"; do
        sed -nE '/\[Round +[0-9]+\]/s/ \([0-9.]+ ms\)$//p' "$CASE/$mode/run.log" > "$CASE/rounds-$mode.txt"
        test "$(wc -l < "$CASE/rounds-$mode.txt")" -eq 10
    done
    cmp "$CASE/rounds-omp.txt" "$CASE/rounds-mpi$nodes.txt"
    cmp "$CASE/omp/sizes.txt" "$CASE/mpi$nodes/sizes.txt"
    echo "Round counters and file sizes agree for mpi$nodes. Full comparison pending."
    touch "$CASE/DONE-$nodes"
    date -Is
    exit 0
fi
if [[ $nodes == 1 ]]; then bash run.sh omp 1; fi
echo "Verification started $(date -Is)"
python3 -u src/tools/p12/verify.py "$CASE/omp" "$CASE/mpi$nodes" --csv "$CASE/mpi$nodes-cc.csv" \
    | tee "$CASE/mpi$nodes-parity.log"
if [[ $nodes == 2 ]]; then python3 strong_scaling.py "$CASE"; fi
touch "$CASE/DONE-$nodes"
date -Is
