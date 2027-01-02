#!/bin/bash
# run_second.sh <candidate> : the second stage of PLAN.md; each case takes and gives back the lock
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections"); b=${1:?candidate}
echo "$(date '+%F %T') Madrid run_second.sh $b bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
one(){ n=$1; shift; grep -q "^${n}_$b exit 0" results/done.txt && return; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_grow.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/${n}_$b.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_grow.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "${n}_$b exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|ERROR" results/${n}_$b.log | cut -c1-330; sleep 3; }
N="PB_SST_TU_INF=0.0005164;PB_SST_MUT_RATIO=0.009"
one N4b nlf0416.dat 4 4.0e6 9 - $b
one H1b p1.dat 0.593 8.18e6 0 0.01/0.01 $b
SET="$N" one T10 naca0012_sharp.dat 10 6.0e6 0 - m,$b,f
one N16 nlf0416.dat 16 4.0e6 9 - m,$b,f
SET="$N" one T15 naca0012_sharp.dat 15 6.0e6 0 - m,$b
SET="$N" one T00 naca0012_sharp.dat 0 6.0e6 0 - m,$b
echo "ended: run_second $b $(date '+%F %T')" >> results/done.txt
