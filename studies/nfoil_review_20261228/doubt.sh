#!/bin/bash
# doubt.sh: the doubtful points past the stall, five runs of one thread
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1; echo "$(date '+%F %H:%M:%S') Madrid doubt.sh (5 x 1 thread) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
printf '%s\n' "0009 xfoil 6e6 21" "23012 xfoil 6e6 22" "23015 xfoil 6e6 23" "23015 rfoil 2.6e6 15" "23021 rfoil 5.9e6 22" | xargs -P 5 -L 1 julia --startup-file=no -t 1 --project=../../TEMP_DELETEABLE/nf1/third_party/JXfoil doubt.jl > results/doubt2.txt 2>&1
echo "doubt ended $(date '+%F %H:%M:%S')" >> results/done.txt
