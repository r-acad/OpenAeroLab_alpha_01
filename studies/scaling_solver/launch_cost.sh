#!/bin/bash
# launch_cost.sh <name> <levels> <steady> <solvers>: one GPU job, its Windows PID recorded
cd "$(dirname "$0")"; PR=$(cygpath -m "$PWD/../.."); R=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=8
julia --startup-file=no --project=$R/solvers/pbcav_s1030/src/pbcav iteration_cost.jl $R $PR/TEMP_DELETEABLE/scaling $PWD/inputs/sharp_a4.toml $PWD/inputs/naca0012_cfd.dat "$2" "$3" "$4" > results/$1.txt 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid iteration_cost $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 8 OPENBLAS 1" >> pids.txt; wait $P; echo "$1 exit $?"
