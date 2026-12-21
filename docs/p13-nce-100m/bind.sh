#!/bin/bash
# SLURM allocates the full host. Rebind the rank before MPI/libgomp initialize.
set -euo pipefail
kind=$1; shift
localid=$SLURM_LOCALID
if [ "$kind" = omp ];then
    expected=$(cat /sys/devices/system/cpu/online)
    test "$localid" = 0
    mem=--interleave=0,1
else
    test "$localid" = 0 || test "$localid" = 1
    expected=$(cat /sys/devices/system/node/node"$localid"/cpulist)
    mem=--membind=$localid
fi
export EXPECT_CPUS="$expected" KIND="$kind"
exec numactl --physcpubind="$expected" "$mem" bash "$PWD/rank.sh" "$@"
