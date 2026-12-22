#!/bin/bash
#SBATCH --job-name=ycp163-8
#SBATCH --partition=v5_192
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --no-requeue
#SBATCH --time=00:25:00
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
test "$SLURM_JOB_NUM_NODES" = 8
root="$PWD/runs"
ref="$PWD/omp-reference"
for file in run.log out.tsv reps.fa; do test -s "$ref/$file"; done
rounds() {
    sed -nE '/\[Round +[0-9]+\]/s/ \([0-9.]+ ms\)$//p' "$1/run.log"
}

# One allocation and one input preflight for both configurations.
mkdir -p "$root"
mkdir "$root/nodes-8"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$root/hosts-8.txt"
test "$(sort -u "$root/hosts-8.txt" | wc -l)" -eq 8
echo "job=$SLURM_JOB_ID hosts=$SLURM_JOB_NODELIST cpus=$SLURM_JOB_CPUS_PER_NODE"
date -Is
sha256sum -c binary.sha256
(cd src; sha256sum --quiet -c ../source.sha256)
rounds "$ref" > "$root/omp-rounds.txt"
test "$(wc -l < "$root/omp-rounds.txt")" -eq 10
CASE="$root/nodes-8" srun --mpi=none --exact --kill-on-bad-exit=1 -N8 -n8 \
    --ntasks-per-node=1 -c48 --cpu-bind=none bash "$PWD/check-node.sh"

export OMP_NUM_THREADS=24
for mode in base prune; do
    export RUNDIR="$root/$mode"
    mkdir "$RUNDIR" "$RUNDIR/tmp"
    cmd=(srun --exact --exclusive --kill-on-bad-exit=1 --cpu-bind=none --distribution=block:block
         -N 8 --mpi=pmi2 -n 16 --ntasks-per-node=2 -c24 bash "$PWD/bind.sh"
         mpi "$PWD/mpi/yclust" easy-cluster -i "$PWD/100.aastore" -o "$RUNDIR/out.tsv"
         --rep-fasta "$RUNDIR/reps.fa" --tmp-dir "$RUNDIR/tmp" -s 0.90 --cov 0.80 --cov-mode 0
         --cluster-mode 0 --memory-limit 128 -t "$OMP_NUM_THREADS" --no-progress
         --mpi-sequence-packed --mpi-local-cc --mpi-parallel-buckets --mpi-bucket-overlap
         --mpi-bucket-profile --mpi-cache-mib 1024 --mpi-basin-parallel-scan --sharded-output
         --mpi-bucket-window-batches 1 --mpi-bucket-rotate --mpi-bucket-sync-profile)
    prune=0
    if [[ $mode == prune ]]; then
        prune=1
        cmd+=(--mpi-bucket-prune)
    fi
    { printf '%q ' "${cmd[@]}"; echo; } > "$RUNDIR/command.txt"
    echo "START $mode $(date -Is)"
    /usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/time.txt" "${cmd[@]}" > "$RUNDIR/run.log" 2>&1 || {
        tail -n 32 "$RUNDIR/run.log"
        exit 2
    }
    (
        cd "$RUNDIR"
        grep -E 'Ingested|Bucket options|stage=Commit |MPI Summary|Total Clusters|Grouping Time|Final Cluster Time|Write Time|Total Wall Time' run.log
        grep -Fq 'across 16 MPI ranks on 8 SMP node(s)' run.log
        grep -Fq 'MPI Summary (16 ranks x 24 threads)' run.log
        grep -Eq 'Total Sequences +: 100000000 ' run.log
        grep -Fq 'transport=packed' run.log
        grep -Fq "window_batches=1 rotate=1 prune=$prune sync=1" run.log
        test "$(grep -Ec '^\[MPI bucket profile\] rank=[0-9]+ enabled=1 ' run.log)" -eq 16
        # Exactly one profile for every rank and round of this single-partition run.
        awk '
            /^\[P16 sync\]/ {
                if ($3 !~ /^rank=[0-9]+$/ || $4 !~ /^step=[0-9]+$/ ||
                    $5 !~ /^round=[0-9]+$/ || $6 !~ /^part=[0-9]+$/ || $7 !~ /^wave=[0-9]+$/) {
                    print "Malformed sync profile:", $0 > "/dev/stderr"
                    bad = 1
                }
                ++seen[substr($3, 6), substr($5, 7)]
                ++rows
            }
            END {
                for (rank = 0; rank < 16; ++rank)
                    for (r = 0; r < 10; ++r)
                        if (seen[rank, r] != 1) {
                            print "Missing or duplicate sync profile for rank", rank, "round", r > "/dev/stderr"
                            bad = 1
                        }
                if (bad || rows != 160) exit 1
            }
        ' run.log
        if [[ $mode != base ]]; then
            for rank in {0..15}; do
                cmp "$root/base/rank-$rank.txt" "rank-$rank.txt"
            done
        fi
        rounds . > rounds.txt
        cmp "$root/omp-rounds.txt" rounds.txt
        for d in out.tsv reps.fa; do grep -Fxq 'num_parts 8' "$d/manifest.txt"; done
        touch FINISHED
    )
    echo "FINISHED $mode $(date -Is)"
done
touch "$root/DONE-8"
