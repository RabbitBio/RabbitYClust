#!/bin/bash
set -euo pipefail
cpus=$(awk '/^Cpus_allowed_list/{print $2}' /proc/self/status)
printf 'rank=%s host=%s local=%s threads=%s cpus=%s\n' "$SLURM_PROCID" "$(hostname -s)" "$SLURM_LOCALID" "$OMP_NUM_THREADS" "$cpus" > "$RUNDIR/rank-$SLURM_PROCID.txt"
numactl --show > "$RUNDIR/memory-$SLURM_PROCID.txt"
test "$(nproc)" = "$OMP_NUM_THREADS" && test "$cpus" = "$EXPECT_CPUS" || { cat "$RUNDIR/rank-$SLURM_PROCID.txt";exit 2; }
if [ "$KIND" = mpi ]; then
    grep -Eq "^membind: *$SLURM_LOCALID *$" "$RUNDIR/memory-$SLURM_PROCID.txt"
else
    grep -Eq '^membind: *0 +1 *$' "$RUNDIR/memory-$SLURM_PROCID.txt"
fi
exec /usr/bin/time -f '%e %M %U %S' -o "$RUNDIR/usage-$SLURM_PROCID.txt" "$@"
