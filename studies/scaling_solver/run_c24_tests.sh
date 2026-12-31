#!/bin/bash
# run_c24_tests.sh <name> <threads>: the steady march's tests on the candidate solver (processor only)
cd "$(dirname "$0")/../../TEMP_DELETEABLE/cand24"; export OPENBLAS_NUM_THREADS=1
julia --startup-file=no --threads=$2 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_steady_march.jl > ../../validation/scaling_solver/results/$1.txt 2>&1 &
p=$!; echo "$(date '+%F %T') Madrid run_c24_tests.sh $1 julia MSYS $p Windows $(cat /proc/$p/winpid) threads $2 OPENBLAS 1" >> ../../validation/scaling_solver/pids.txt; wait $p
