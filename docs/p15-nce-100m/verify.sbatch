#!/bin/bash
#SBATCH --job-name=ycp15-check
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --time=00:12:00
#SBATCH --output=shard8/check-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
export LC_ALL=C
out=shard8/runs/shard8
test -f "$out/FINISHED"
date -Is
python3 -Bu shard8/verify_shards.py omp-reference "$out" --csv "$out/cc.csv" \
    > "$out/parity.log" 2> "$out/parts.log" || { tail -n 20 "$out/parts.log"; exit 1; }
cat "$out/parity.log"
diff -u runs/scan8/parity.log "$out/parity.log"
touch "$out/PARITY"
date -Is
