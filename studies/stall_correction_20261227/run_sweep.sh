#!/bin/bash
# run_sweep.sh <name> <section> <Re> <ncrit> <angle:model>...: one sweep of sweep.jl with worktree st1
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/st1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=${TR_WALL:-300}
julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav sweep.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/${IN:-plain}.toml")" "$@" > results/sweep_$1.log 2>&1 < /dev/null & P=$!; sleep 1
echo "$(date '+%F %T') Madrid sweep.jl $1 (st1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') sweep $1 exit $e" >> results/run.log
