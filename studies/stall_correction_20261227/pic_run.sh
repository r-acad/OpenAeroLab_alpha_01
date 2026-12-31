#!/bin/bash
# pic_run.sh <section> <angle> <Re> <turbulent|predicted>: the two runs of one picture (plain, corrected) as Airfoil Lab runs them, with the solver and app of worktree st2; folders TEMP_DELETEABLE/st_pic/<section>_<angle>_<layer>_<model>
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); L=$(cygpath -m $T/st2); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; mkdir -p $T/st_pic/root results/pic
for m in standard corrected; do n=$1_$2_$4_$m; julia --startup-file=no --project=$L/third_party/JXfoil pic_run.jl $L "$(cygpath -m $T/st_pic/root)" "$(cygpath -m $PWD/sections/$1.dat)" $n $2 $3 $4 $m "$(cygpath -m $T/st_pic/$n)" > results/pic/$n.txt 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid pic_run.jl $n (st2) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') pic $n exit $e" >> results/run.log; done
