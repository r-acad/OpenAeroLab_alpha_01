#!/bin/bash
# run_grow.sh <levels> [N4g | H3] : candidates of candidates.jl on a case (folder N4gw or H3w, log with the levels' names); takes the lock between two cases of run_all.sh
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections")
g=$(grep "^stations held for N4g:" results/done.txt | tail -n 1 | sed 's/.*: //')
L=$(echo "${1:-o8,b7,b7w}" | tr , _)
one(){ n=$1; shift; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_grow.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/${n}_$L.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_grow.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|ERROR" results/${n}_$L.log | cut -c1-230; }
case ${2:-N4g} in
 N4g) one N4gw nlf0416.dat 4 4.0e6 0 "$g" $1;;
 H3) one H3w p3.dat -0.293 1.027e7 0 0.01/0.01 $1;;
esac
