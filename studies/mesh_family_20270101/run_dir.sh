#!/bin/bash
# run_dir.sh : case N4gd of PLAN.md; takes the lock between two cases of run_all.sh
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections"); n=N4gd
g=$(grep "^stations held for N4g:" results/done.txt | tail -n 1 | sed 's/.*: //'); julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_dir.jl $R "$(cygpath -m "$T/lam_s")" "$S/nlf0416.dat" $n 4 4.0e6 0 "$g" t,n,k > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
echo "$(date '+%F %T') Madrid run_dir.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|ERROR" results/$n.log | cut -c1-260
