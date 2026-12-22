#!/bin/bash
#SBATCH --job-name=ycp15-shard
#SBATCH --partition=v5_192
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --no-requeue
#SBATCH --time=00:15:00
#SBATCH --output=shard8/bench-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source ./env.sh
export LC_ALL=C I_MPI_DEBUG=3 I_MPI_PIN=0 OMP_DISPLAY_ENV=TRUE
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=1 GOMP_SPINCOUNT=1000 YCLUST_LSH_TIMING=1
unset OMP_NUM_THREADS
test "$SLURM_JOB_NUM_NODES" = 8
test -s omp-reference/reps.fa && test -s omp-reference/out.tsv || exit 3
root="$PWD/shard8/runs"
export RUNDIR="$root/shard8"
mkdir "$root" "$root/nodes-8" "$RUNDIR" "$RUNDIR/tmp"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$root/hosts-8.txt"
test "$(sort -u "$root/hosts-8.txt" | wc -l)" = 8
echo "job=$SLURM_JOB_ID hosts=$SLURM_JOB_NODELIST cpus=$SLURM_JOB_CPUS_PER_NODE"
date -Is
sha256sum -c binary.sha256
(cd src; sha256sum --quiet -c ../source.sha256)
CASE="$root/nodes-8" srun --mpi=none --exact --kill-on-bad-exit=1 -N8 -n8 \
    --ntasks-per-node=1 -c48 --cpu-bind=none bash "$PWD/check-node.sh"
export OMP_NUM_THREADS=24
cmd=(srun --exact --exclusive --kill-on-bad-exit=1 --cpu-bind=none --distribution=block:block
     -N 8 --mpi=pmi2 -n 16 --ntasks-per-node=2 -c24 bash "$PWD/bind.sh"
     mpi "$PWD/mpi/yclust" easy-cluster -i "$PWD/100.aastore" -o "$RUNDIR/out.tsv"
     --rep-fasta "$RUNDIR/reps.fa" --tmp-dir "$RUNDIR/tmp" -s 0.90 --cov 0.80 --cov-mode 0
     --cluster-mode 0 --memory-limit 128 -t "$OMP_NUM_THREADS" --no-progress
     --mpi-sequence-packed --mpi-local-cc --mpi-parallel-buckets --mpi-bucket-overlap
     --mpi-bucket-profile --mpi-cache-mib 1024 --mpi-basin-parallel-scan --sharded-output)
printf '%q ' "${cmd[@]}" > "$RUNDIR/command.txt"
echo "START shard8 $(date -Is)"
/usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/time.txt" "${cmd[@]}" > "$RUNDIR/run.log" 2>&1 || {
    tail -n 32 "$RUNDIR/run.log"
    exit 2
}
rounds() {
    sed -nE '/\[Round +[0-9]+\]/s/ \([0-9.]+ ms\)$//p' "$1/run.log"
}
rounds omp-reference > "$root/omp-rounds.txt"
cd "$RUNDIR"
grep -E 'Ingested|stage=BasinCompute |MPI Summary|Total Clusters|Grouping Time|Final Cluster Time|Write Time|Total Wall Time' run.log
grep -Fq 'across 16 MPI ranks on 8 SMP node(s)' run.log
grep -Fq 'MPI Summary (16 ranks x 24 threads)' run.log
grep -Fq 'thread_multiple=1 transport=packed service_threads=1' run.log
rounds . > rounds.txt
test "$(wc -l < rounds.txt)" = 10
cmp "$root/omp-rounds.txt" rounds.txt
for d in out.tsv reps.fa; do
    test -s "$d/manifest.txt"
    cat "$d/manifest.txt"
done
touch FINISHED
echo "FINISHED shard8 $(date -Is)"
