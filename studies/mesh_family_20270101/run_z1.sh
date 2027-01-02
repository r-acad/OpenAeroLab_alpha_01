#!/bin/bash
# run_z1.sh : PLAN.md's second stage for the rows z1, on the card after run_wall.sh has ended; each case takes and gives back the lock. Results in results/<case>_z1 (m and z1) and results/<case>_f
cd "$(dirname "$0")" || exit 1; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/wo1"); S=$(cygpath -m "$PWD/sections"); Z="z1=0.1+0.6:4+1"
echo "$(date '+%F %T') Madrid run_z1.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^ended: run_wall" results/done.txt; do sleep 20; done
one(){ k=$1; n=$2; shift 2; grep -q "^$n exit 0" results/done.txt && return; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_$k.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_$k.jl $n (wo1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|^MESH|ERROR|FAILED" results/$n.log | cut -c1-330; sleep 90; }
both(){ n=$1; lv=$2; shift 2; one option ${n}_z1 "$@" "$lv"; [ "$F" = no ] || one grow ${n}_f "$@" f; }   # levels of the option run; f by family.jl
N="PB_SST_TU_INF=0.0005164;PB_SST_MUT_RATIO=0.009"; C="PB_SST_SEPARATION=griffin2026"
F=no both N4 "$Z" nlf0416.dat 4 4.0e6 9 -
F=no both H1 "$Z" p1.dat 0.593 8.18e6 0 0.01/0.01
both N10 "m,$Z" nlf0416.dat 10 4.0e6 9 -
both S6 "m,$Z" s805.dat 6 1.0e6 9 -
both L1 "m,$Z" nlf0416.dat 1.4 1.0e6 5 -
both F4 "m,$Z" n65415_flap15.dat 4 2.2e6 9 -
SET="$N" both T10 "$Z" naca0012_sharp.dat 10 6.0e6 0 -
both N16 "$Z" nlf0416.dat 16 4.0e6 9 -
both N14 "m,$Z" nlf0416.dat 14 4.0e6 9 -
both S10 "m,$Z" s805.dat 10 1.0e6 9 -
SET="$C" both C12 "m,$Z" nlf0416.dat 12 4.0e6 9 -
SET="$N" both T15 "$Z" naca0012_sharp.dat 15 6.0e6 0 -
SET="$N" both T00 "$Z" naca0012_sharp.dat 0 6.0e6 0 -
echo "ended: run_z1 $(date '+%F %T')" >> results/done.txt
