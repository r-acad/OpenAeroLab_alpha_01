#!/bin/bash
# run.sh <workers> : the 40 cases of count.jl, shared out among the workers, one thread each; finished cases are skipped
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1; J=$(cygpath -m ../../TEMP_DELETEABLE/pd1/third_party/JXfoil)
for k in $(seq $1); do nice -n 10 julia --startup-file=no --project=$J count.jl $(seq $k $1 40) > results/worker_$k.log 2>&1 & echo "$(date '+%F %T') count.jl worker $k of $1 MSYS $! Windows $(cat /proc/$!/winpid) threads 1" >> pids.txt; done; wait; echo "$(date '+%F %T') run.sh ended" >> pids.txt
