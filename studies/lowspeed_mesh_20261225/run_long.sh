#!/bin/bash
# run_long.sh <number=case>: one case with the app's own time limit (7,200 s) and its history
cd "$(dirname "$0")"; UI=$(cygpath -m "$(realpath ../../TEMP_DELETEABLE/ui1)"); PR=$(cygpath -m "$(realpath ../..)"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=7200
n=${1%%=*}; c=${1#*=}; while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 5; done
julia --startup-file=no --threads=2 --project=$UI/solvers/pbcav_s1030/src/pbcav flow_long.jl $UI $PR flow $c > flow_c$n.out 2>&1 & p=$!; sleep 0.5
echo "$(date '+%F %T') Madrid flow c$n julia MSYS $p Windows $(cat /proc/$p/winpid) $c limit 7200" >> pids.txt; wait $p; echo "$(date '+%F %T') flow c$n exit $?" >> pids.txt; grep "^CASE" flow_c$n.out
