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
cd "$SLURM_SUBMIT_DIR"
source ./env.sh
export LC_ALL=C I_MPI_DEBUG=3 I_MPI_PIN=0 OMP_DISPLAY_ENV=TRUE
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=1 GOMP_SPINCOUNT=1000 YCLUST_LSH_TIMING=1
unset OMP_NUM_THREADS
nodes=$SLURM_JOB_NUM_NODES
case "$nodes" in
    1|2) modes=(scan) ;;
    4|8) modes=(base scan prof-scan prof-base) ;;
    *) exit 2 ;;
esac
ranks=$((nodes * 2))
ref="$PWD/omp-reference"
root="$PWD/runs"
test -s "$ref/reps.fa" && test -s "$ref/out.tsv" || exit 3
mkdir -p "$root"
mkdir "$root/nodes-$nodes"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$root/hosts-$nodes.txt"
test "$(sort -u "$root/hosts-$nodes.txt" | wc -l)" = "$nodes"
echo "job=$SLURM_JOB_ID hosts=$SLURM_JOB_NODELIST cpus=$SLURM_JOB_CPUS_PER_NODE"
date -Is
sha256sum -c binary.sha256
(cd src; sha256sum --quiet -c ../source.sha256)
CASE="$root/nodes-$nodes" srun --mpi=none --exact --kill-on-bad-exit=1 -N "$nodes" -n "$nodes" \
    --ntasks-per-node=1 -c48 --cpu-bind=none bash "$PWD/check-node.sh"
export OMP_NUM_THREADS=24
rounds() {
    sed -nE '/\[Round +[0-9]+\]/s/ \([0-9.]+ ms\)$//p' "$1/run.log"
}
rounds "$ref" > "$root/omp-rounds-$nodes.txt"
test "$(wc -l < "$root/omp-rounds-$nodes.txt")" -eq 10
# Only the missing P14.1 timings on 1 and 2 nodes. Full A/B on 4 and 8.
for mode in "${modes[@]}"; do
    tag=$mode$nodes
    export RUNDIR="$root/$tag"
    mkdir "$RUNDIR" "$RUNDIR/tmp"
    cmd=(srun --exact --exclusive --kill-on-bad-exit=1 --cpu-bind=none --distribution=block:block
         -N "$nodes" --mpi=pmi2 -n "$ranks" --ntasks-per-node=2 -c24 bash "$PWD/bind.sh"
         mpi "$PWD/mpi/yclust" easy-cluster -i "$PWD/100.aastore" -o "$RUNDIR/out.tsv"
         --rep-fasta "$RUNDIR/reps.fa" --tmp-dir "$RUNDIR/tmp" -s 0.90 --cov 0.80 --cov-mode 0
         --cluster-mode 0 --memory-limit 128 -t "$OMP_NUM_THREADS" --no-progress
         --mpi-sequence-packed --mpi-local-cc --mpi-parallel-buckets --mpi-bucket-overlap
         --mpi-bucket-profile --mpi-cache-mib 1024)
    if [[ $mode == *scan ]]; then cmd+=(--mpi-basin-parallel-scan); fi
    if [[ $mode == prof-* ]]; then cmd+=(--mpi-basin-profile); fi
    printf '%q ' "${cmd[@]}" > "$RUNDIR/command.txt"
    echo "START $tag $(date -Is)"
    /usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/time.txt" "${cmd[@]}" > "$RUNDIR/run.log" 2>&1 || {
        tail -n 32 "$RUNDIR/run.log"
        exit 2
    }
    (
        cd "$RUNDIR"
        grep -E 'stage=BasinCompute |Giant basins|MPI Summary|Total Clusters|Grouping Time|Final Cluster Time|Write Time|Total Wall Time' run.log
        grep -Eq 'Total Sequences +: 100000000 ' run.log
        grep -Fq "across $ranks MPI ranks on $nodes SMP node(s)" run.log
        grep -Fq "MPI Summary ($ranks ranks x 24 threads)" run.log
        if (( nodes == 1 )); then
            grep -Fq '(shared input)' run.log
            grep -Fq 'sequence RMA bypassed' run.log
        else
            grep -Fq '(partitioned input)' run.log
            grep -Fq 'thread_multiple=1 transport=packed service_threads=1' run.log
        fi
        if [[ $mode == prof-* ]]; then
            test "$(grep -Fc '[MPI basin] rank=' run.log)" -eq "$ranks"
        fi
        rounds . > rounds.txt
        cmp "$root/omp-rounds-$nodes.txt" rounds.txt
        wc -c out.tsv reps.fa > sizes.txt
        cmp "$ref/sizes.txt" sizes.txt
        touch FINISHED
    )
    echo "FINISHED $tag $(date -Is)"
done
touch "$root/DONE-$nodes"
