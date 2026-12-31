#!/bin/bash
# run_start.sh <name> <section> <Re> <ncrit> <angle:coarse angle|same[:seconds]>...: start_gpu.jl with the combined solver (worktree mg1)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; n=$1; shift; mkdir -p results/start
julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav start_gpu.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/griffin.toml")" "$@" > results/start/$n.log 2>&1 < /dev/null & P=$!; sleep 1
echo "$(date '+%F %T') Madrid start_gpu.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') start $n exit $e" >> results/run.log
