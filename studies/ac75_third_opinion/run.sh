#!/bin/bash
# run.sh <name> <section file> <alpha:Re:ncrit[:xu/xl],...> [input.toml]: one GPU job (solver of lam1, 4 threads) with its Windows PID recorded in pids.txt
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/lam1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 TR_WALL=${TR_WALL:-300}
I=${4:-../laminar_transition/inputs/sharp.toml}
julia --startup-file=no --project=$R/solvers/pbcav_s1030/src/pbcav ../laminar_transition/tr_runs.jl $R "$(cygpath -m "$T/lam_s")" $I "$(cygpath -m "$V/$2")" "$(cygpath -m "$V/results/$1")" "$3" > results/$1.txt 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid tr_runs $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$1 exit $?" >> results/chain.txt
