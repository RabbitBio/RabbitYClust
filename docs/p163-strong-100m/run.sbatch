#!/bin/bash
#SBATCH --partition=v5_192
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --no-requeue
#SBATCH --time=00:30:00
#SBATCH --output=bench-%j.log
set -eo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
source ./env.sh
set -u
export LC_ALL=C I_MPI_DEBUG=3 I_MPI_PIN=0 OMP_DISPLAY_ENV=TRUE
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=1 GOMP_SPINCOUNT=1000 YCLUST_LSH_TIMING=1
unset OMP_NUM_THREADS
nodes=$SLURM_JOB_NUM_NODES
case "$nodes" in 1|2|4|8) ;; *) exit 2;; esac
mode=${1:-mpi}
ranks=$((nodes*2))
tag=n$nodes
if [[ "$mode" == omp ]]; then
    test "$nodes" = 1
    tag=omp
else
    test "$mode" = mpi
fi
export CASE="$PWD/runs/nodes-$tag" RUNDIR="$PWD/runs/$tag"
mkdir -p "$PWD/runs"
mkdir "$CASE" "$RUNDIR" "$RUNDIR/tmp"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$RUNDIR/hosts.txt"
test "$(sort -u "$RUNDIR/hosts.txt" | wc -l)" = "$nodes"
echo "job=$SLURM_JOB_ID run=$tag hosts=$SLURM_JOB_NODELIST cpus=$SLURM_JOB_CPUS_PER_NODE"
date -Is
sha256sum -c binary.sha256
(cd src; sha256sum --quiet -c ../source.sha256)
srun --mpi=none --exact --kill-on-bad-exit=1 -N "$nodes" -n "$nodes" \
    --ntasks-per-node=1 -c48 --cpu-bind=none bash "$PWD/check-node.sh"
cmd=(srun --exact --exclusive --kill-on-bad-exit=1 --cpu-bind=none --distribution=block:block -N "$nodes")
if [[ "$mode" == mpi ]]; then
    export OMP_NUM_THREADS=24
    cmd+=(--mpi=pmi2 -n "$ranks" --ntasks-per-node=2 -c24)
else
    export OMP_NUM_THREADS=48
    cmd+=(--mpi=none -n1 --ntasks-per-node=1 -c48)
fi
cmd+=(bash "$PWD/bind.sh" "$mode" "$PWD/$mode/yclust" easy-cluster -i "$PWD/100.aastore"
      -o "$RUNDIR/out.tsv" --rep-fasta "$RUNDIR/reps.fa" --tmp-dir "$RUNDIR/tmp"
      -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 128
      -t "$OMP_NUM_THREADS" --no-progress)
if [[ "$mode" == mpi ]]; then
    cmd+=(--mpi-sequence-packed --mpi-local-cc --mpi-parallel-buckets --mpi-bucket-overlap
          --mpi-bucket-profile --mpi-cache-mib 1024 --mpi-basin-parallel-scan --sharded-output
          --mpi-bucket-window-batches 1 --mpi-bucket-rotate --mpi-bucket-sync-profile --mpi-bucket-prune)
fi
{ printf '%q' "${cmd[0]}"; printf ' %q' "${cmd[@]:1}"; echo; } > "$RUNDIR/command.txt"
echo "START $tag $(date -Is)"
/usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/time.txt" "${cmd[@]}" > "$RUNDIR/run.log" 2>&1 || {
    tail -n 30 "$RUNDIR/run.log"
    exit 2
}
echo "STOP $tag $(date -Is)"
cd "$RUNDIR"
grep -E 'Ingested|Bucket options|MPI Summary|Total Clusters|Grouping Time|Final Cluster Time|Write Time|Total Wall Time' run.log
grep -Eq 'Total Sequences +: 100000000 ' run.log
test "$(grep -Ec '\[Round +[0-9]+\]' run.log)" -eq 10
if [[ "$mode" == mpi ]]; then
    grep -Fq "across $ranks MPI ranks on $nodes SMP node(s)" run.log
    grep -Fq "MPI Summary ($ranks ranks x 24 threads)" run.log
    grep -Fq 'rotate=1 prune=1 sync=1' run.log
    test "$(grep -c '^\[P16 sync\] rank=' run.log)" -eq "$((10*ranks))"
    for dir in out.tsv reps.fa; do
        grep -Fxq "num_parts $nodes" "$dir/manifest.txt"
        wc -c "$dir"/group_*/* > "$dir.sizes"
    done
else
    test -s out.tsv && test -s reps.fa
    if grep -q 'MPI Summary' run.log; then exit 3; fi
fi
touch FINISHED
echo "FINISHED $tag $(date -Is)"
