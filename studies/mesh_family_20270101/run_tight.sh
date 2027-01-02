#!/bin/bash
# run_tight.sh : the pairs with tighter stopping limits (factor 0.02, PLAN.md)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TOL=0.02; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections")
echo "$(date '+%F %T') Madrid run_tight.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
g=$(grep "^stations held for N4g:" results/done.txt | tail -n 1 | sed 's/.*: //')
one(){ n=$1; shift; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_family.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_family.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|ERROR" results/$n.log | cut -c1-250; sleep 3; }
one H3tight2 p3.dat -0.293 1.027e7 0 0.01/0.01 m
one N4gtight2 nlf0416.dat 4 4.0e6 0 "$g" m
