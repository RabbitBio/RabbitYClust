#!/bin/bash
#SBATCH --job-name=ycp163-check
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --no-requeue
#SBATCH --time=00:20:00
#SBATCH --output=check-%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
export LC_ALL=C
test -f runs/DONE-8
check_run() {
    local out="runs/$1"
    test -f "$out/FINISHED"
    echo "Checking $1 $(date -Is)"
    python3 -Bu src/tools/p15/verify_shards.py omp-reference "$out" --csv "$out/cc.csv" \
        > "$out/parity.log" 2> "$out/parts.log" || { tail -n 20 "$out/parts.log"; exit 1; }
    cat "$out/parity.log"
    if [[ -f reference-parity.log ]]; then
        diff -u <(head -n 3 reference-parity.log) <(head -n 3 "$out/parity.log")
    fi
    touch "$out/PARITY"
    echo "Verified $1 $(date -Is)"
}
# Read the two pairs of shard streams concurrently after releasing all benchmark nodes.
pids=()
for mode in base prune; do
    check_run "$mode" &
    pids+=($!)
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
test "$status" -eq 0
touch runs/PARITY-8
# Optional quota housekeeping, only for new benchmark files. Keep both
# names and link each shard only after checking the entire byte stream.
if [[ -n ${IDENTICAL_SHARDS:-} ]]; then
    test -f "$IDENTICAL_SHARDS/PARITY"
    for dir in out.tsv reps.fa; do
        for file in "$IDENTICAL_SHARDS/$dir"/group_0000/*; do
            part="${file#"$IDENTICAL_SHARDS"/}"
            for mode in base prune; do
                dst="runs/$mode/$part"
                cmp "$file" "$dst"
                if ! [[ "$file" -ef "$dst" ]]; then
                    ln "$file" "$dst.link-$SLURM_JOB_ID"
                    mv -T "$dst.link-$SLURM_JOB_ID" "$dst"
                fi
            done
        done
    done
    echo "All newly verified shards share storage with the previous identical 8-node run."
fi
date -Is
