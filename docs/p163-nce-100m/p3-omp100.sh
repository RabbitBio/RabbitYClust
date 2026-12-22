#!/bin/bash
set -eo pipefail
umask 077
source env.sh
mkdir -p omp100/tmp
export OMP_NUM_THREADS=72 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE YCLUST_LSH_TIMING=1
numactl --physcpubind=0-71 --interleave=0,1 omp/yclust easy-cluster -i 100.aastore -o omp100/out.tsv --rep-fasta omp100/reps.fa --tmp-dir omp100/tmp -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 128 -t 72 --no-progress >omp100/run.log 2>&1
sha256sum omp100/out.tsv omp100/reps.fa >omp100/output.sha256
cat omp100/output.sha256
grep -E 'Total Clusters|Total Sequences' omp100/run.log
