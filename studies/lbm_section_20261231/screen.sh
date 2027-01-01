#!/bin/bash
# screen.sh: the short box of n6 on the processor with one thing changed at a time (PLAN.md, 1 January 2027), two lanes of 10 threads, code frozen in code_scr
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1; E=$(cygpath -m "$PWD/../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav")
N6="x1=0.72 span=0.052 fine=0.69:0.16,0.685:0.125 soak=0.03 units=1.2 block=0.2 every=5"
one() { n=$1; shift; [ -f results/runs/$n.toml ] && { echo "$n is there"; return; }; echo "$(date '+%F %T') Madrid section.jl $n (code_scr) bash $$ threads 10" >> pids.txt; julia --startup-file=no --threads=10 --project="$E" code_scr/section.jl $n $N6 "$@" > results/logs/$n.log 2>&1; echo "$(date '+%F %T') $n exit $?"; }
( one sa1 m=250 ani=-0.033333; one sc25 m=250 csgs=0.25 ) & ( one sa5 m=250 ani=-0.166667; one sf15 m=375 ) & wait
