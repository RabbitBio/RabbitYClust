#!/usr/bin/env bash
# Run on the dual 36-core A5000 host, from the build parent directory.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
bench=(python3.12 -u "$here/bench.py")
report=(python3.12 -u "$here/summarize.py")
exec 8>stage.lock
flock -n 8
if [ -f STOP ]; then echo "paused at run boundary"; exit 1; fi
"${bench[@]}" accuracy
"${bench[@]}" check --thresholds 90 50
"${report[@]}"
for size in 10 100; do
    "${bench[@]}" prepare --sizes "$size"
    for t in 36 72 18 9; do
        variants=(1 2 4 8 all)
        if [[ "$t" == 72 || "$t" == 9 ]]; then variants=(all 8 4 2 1); fi
        "${bench[@]}" scale --sizes "$size" --threads "$t" --variants "${variants[@]}"
        "${report[@]}"
    done
    "${bench[@]}" serial --sizes "$size" --threads 36 72 --variants 2 4 8 all
    "${report[@]}"
done
echo "Stage 1 measurements finished"
