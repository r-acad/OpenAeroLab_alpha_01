#!/bin/bash
# run_wall.sh : PLAN.md's runs on the graphics card, one after the other; each case takes and gives back the lock. Results in ../mesh_family_20270101/results/<case>
M="$(cd "$(dirname "$0")/../mesh_family_20270101" && pwd)"; cd "$M" || exit 1; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/wo1"); S=$(cygpath -m "$PWD/sections")
g=$(grep "^stations held for N4g:" results/done.txt | tail -n 1 | sed 's/.*: //'); N="PB_SST_TU_INF=0.0005164;PB_SST_MUT_RATIO=0.009"; W="PB_WALL_OMEGA=corrected"
echo "$(date '+%F %T') Madrid run_wall.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
one(){ k=$1; n=$2; shift 2; grep -q "^$n exit 0" results/done.txt && return; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_$k.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_$k.jl $n (wo1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|^MESH|ERROR|FAILED" results/$n.log | cut -c1-330; sleep 90; }
SET="$W" one grow H3_corr p3.dat -0.293 1.027e7 0 0.01/0.01 s,c,m,f
SET="$W" one grow N4g_corr nlf0416.dat 4 4.0e6 0 "$g" s,c,m,f
one option N4g_rows nlf0416.dat 4 4.0e6 0 "$g" z1=0.1+0.6:4+1,z2=0.1+0.5:3+1
one option H3_rows p3.dat -0.293 1.027e7 0 0.01/0.01 z1=0.1+0.6:4+1,z2=0.1+0.5:3+1
SET="$N;$W" one option T10_corr naca0012_sharp.dat 10 6.0e6 0 - s,m
SET="$N" one option T10_now naca0012_sharp.dat 10 6.0e6 0 - s,m
SET="$W" one option N4g_both nlf0416.dat 4 4.0e6 0 "$g" z1=0.1+0.6:4+1
SET="$W" one option H3_both p3.dat -0.293 1.027e7 0 0.01/0.01 z1=0.1+0.6:4+1
SET="$N;$W" one option T00_corr naca0012_sharp.dat 0 6.0e6 0 - s,m
SET="$N" one option T00_now naca0012_sharp.dat 0 6.0e6 0 - s,m
SET="$N;$W" one option T15_corr naca0012_sharp.dat 15 6.0e6 0 - s,m
SET="$N" one option T15_now naca0012_sharp.dat 15 6.0e6 0 - s,m
SET="$W" one option N4_corr nlf0416.dat 4 4.0e6 9 - s,m
SET="$W" one option N16_corr nlf0416.dat 16 4.0e6 9 - s,m
one option N16_now nlf0416.dat 16 4.0e6 9 - s,m
echo "ended: run_wall $(date '+%F %T')" >> results/done.txt
