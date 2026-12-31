#!/bin/bash
# chain4.sh (after chain3): section p1 through the app at its target incidence (Standard mesh, turbulent), for the pictures
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/lam1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4
until grep -q "chain3 done" results/chain.txt; do sleep 10; done
while ls $T/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done
julia --startup-file=no --project=$R/third_party/JXfoil ../laminar_transition/app_run.jl $R "$(cygpath -m "$V/../..")" "$(cygpath -m "$V/sections/p1.dat")" ac75_p1 $(julia --startup-file=no target.jl 1) 3.4980e6 turbulent 9 "$(cygpath -m "$T/ac75_pic")" > results/app_p1.txt 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid app_run p1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "app_p1 exit $?" >> results/chain.txt; echo "chain4 done $(date '+%F %T')" >> results/chain.txt
