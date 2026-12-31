#!/bin/bash
# timing2.sh: rule D1 with the final form of the check, seven polars side by side, one thread each
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for c in 0012 s814 618 du97 naca4412 nlf0416 s805; do julia --startup-file=no -t 1 --project=../../TEMP_DELETEABLE/nf1/third_party/JXfoil timing2.jl $c > results/timing2/$c.txt 2>&1 & echo "$(date '+%F %H:%M:%S') Madrid timing2.jl $c julia MSYS $! windows $(cat /proc/$!/winpid) threads 1" >> pids.txt; done; wait
echo "timing2 ended $(date '+%F %H:%M:%S')" >> results/done.txt
