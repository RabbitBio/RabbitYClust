#!/bin/bash
set -euo pipefail
umask 077
mode=$1
nodes=$2
test "$nodes" = "$SLURM_JOB_NUM_NODES"
tag=$mode
if [[ $mode == mpi ]]; then tag=mpi$nodes; fi
export RUNDIR="$CASE/$tag"
mkdir "$RUNDIR" "$RUNDIR/tmp"
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=1 GOMP_SPINCOUNT=1000 YCLUST_LSH_TIMING=1
cmd=(srun --exact --exclusive --kill-on-bad-exit=1 --cpu-bind=none --distribution=block:block -N "$nodes")
opts=()
if [[ $mode == omp ]]; then
    test "$nodes" = 1
    export OMP_NUM_THREADS=48
    cmd+=(--mpi=none -n1 --ntasks-per-node=1 -c48)
else
    test "$mode" = mpi
    export OMP_NUM_THREADS=24
    ranks=$((nodes*2))
    cmd+=(--mpi=pmi2 -n "$ranks" --ntasks-per-node=2 -c24)
    opts+=(--mpi-sequence-packed --mpi-local-cc --mpi-parallel-buckets
           --mpi-bucket-overlap --mpi-bucket-profile --mpi-cache-mib 1024)
fi
cmd+=(bash "$PWD/bind.sh" "$mode" "$PWD/$mode/yclust" easy-cluster
      -i "$PWD/100.aastore" -o "$RUNDIR/out.tsv" --rep-fasta "$RUNDIR/reps.fa"
      --tmp-dir "$RUNDIR/tmp" -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0
      --memory-limit 128 -t "$OMP_NUM_THREADS" --no-progress)
if (( ${#opts[@]} )); then cmd+=("${opts[@]}"); fi
printf '%q ' "${cmd[@]}" > "$RUNDIR/command.txt"
echo "START $tag $(date -Is)"
/usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/time.txt" "${cmd[@]}" > "$RUNDIR/run.log" 2>&1 || {
    tail -n 32 "$RUNDIR/run.log"
    exit 2
}
cd "$RUNDIR"
grep -E 'Ingested|FinalCluster basins|LSH alignments|MPI Summary|Total Clusters|Grouping Time|Final Cluster Time|Write Time|Total Wall Time|Alignment Telemetry|MPI bucket profile|\[P13\]' run.log
grep -Eq 'Total Sequences +: 100000000 ' run.log
if [[ $mode == mpi ]]; then
    grep -Fq "across $ranks MPI ranks on $nodes SMP node(s)" run.log
    grep -Fq "MPI Summary ($ranks ranks x 24 threads)" run.log
    if [[ $nodes == 1 ]]; then
        grep -Fq '(shared input)' run.log
        grep -Fq 'sequence RMA bypassed' run.log
    else
        grep -Fq '(partitioned input)' run.log
        grep -Fq 'thread_multiple=1 transport=packed service_threads=1' run.log
    fi
else
    if grep -q 'MPI Summary' run.log; then exit 3; fi
fi
test -s out.tsv
test -s reps.fa
wc -c out.tsv reps.fa > sizes.txt
touch FINISHED
echo "FINISHED $tag $(date -Is)"
