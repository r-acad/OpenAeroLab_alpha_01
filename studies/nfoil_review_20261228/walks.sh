#!/bin/bash
# walks.sh: walks.jl on the seven sections of the study and the twelve held-out ones, both sets of equations, 14 side by side
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1; echo "$(date '+%F %H:%M:%S') Madrid walks.sh (14 x 1 thread) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
for e in rfoil xfoil; do for c in 0012 s814 618 du97 naca4412 nlf0416 s805 0009 1412 2412 2415 2418 4415 4418 4421 23012 23015 23018 23021; do echo "$c $e"; done; done | xargs -P 14 -L 1 bash -c 'julia --startup-file=no -t 1 --project=../../TEMP_DELETEABLE/nf1/third_party/JXfoil walks.jl $0 $1 > results/walks/$0_$1.txt 2>&1'
echo "walks ended $(date '+%F %H:%M:%S')" >> results/done.txt
