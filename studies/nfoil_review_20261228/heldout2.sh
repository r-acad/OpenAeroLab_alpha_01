#!/bin/bash
# heldout2.sh: the 24 held-out cases again with the final form of the check, 8 runs of one thread at a time
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1; echo "$(date '+%F %H:%M:%S') Madrid heldout2.sh (8 x 1 thread) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
for c in $(grep -v '^section' measured/held_out.csv | grep -oE '^[0-9]{4,5}' | sort -u); do for e in xfoil rfoil; do echo "$c $e"; done; done | xargs -P 8 -L 1 julia --startup-file=no -t 1 --project=../../TEMP_DELETEABLE/nf1/third_party/JXfoil heldout.jl > results/heldout2.log 2>&1
echo "heldout2 ended $(date '+%F %H:%M:%S')" >> results/done.txt
