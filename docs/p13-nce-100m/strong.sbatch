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
test "$nodes" = 1 || test "$nodes" = 2
export CASE="$PWD/runs"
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
if [[ $nodes == 1 ]]; then bash run.sh omp 1; fi
echo "Verification started $(date -Is)"
python3 -u src/tools/p12/verify.py "$CASE/omp" "$CASE/mpi$nodes" --csv "$CASE/mpi$nodes-cc.csv" \
    | tee "$CASE/mpi$nodes-parity.log"
if [[ $nodes == 2 ]]; then python3 strong_scaling.py "$CASE"; fi
touch "$CASE/DONE-$nodes"
date -Is
