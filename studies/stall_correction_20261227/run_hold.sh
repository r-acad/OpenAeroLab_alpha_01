#!/bin/bash
# run_hold.sh <name> <section> <Re> <ncrit> <angle:hold>...: hold_gpu.jl with worktree st3
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/st3"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; n=$1; shift; mkdir -p results/hold
julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav hold_gpu.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/griffin.toml")" "$@" > results/hold/$n.log 2>&1 < /dev/null & P=$!; sleep 1
echo "$(date '+%F %T') Madrid hold_gpu.jl $n (st3) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') hold $n exit $e" >> results/run.log
