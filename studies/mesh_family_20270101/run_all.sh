#!/bin/bash
# run_all.sh : the runs of PLAN.md, one case after another; the lock is taken and given back by each case
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections"); echo "$(date '+%F %T') Madrid run_all.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
one(){ n=$1; shift; grep -q "^$n exit 0" results/done.txt 2>/dev/null && return; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_family.jl $R "$(cygpath -m "$T/lam_s")" "$S/$1" "$n" "${@:2}" > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_family.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; sleep 3; }
H3="p3.dat -0.293 1.027e7 0 0.01/0.01"; H5="p5.dat -0.401 1.027e7 0 0.01/0.01"; H1="p1.dat 0.593 8.18e6 0 0.01/0.01"
h(){ set -- "$1" $2 "$3"; one "$1" "$2" "$3" "$4" "$5" "$6" "$7"; }
one N4 nlf0416.dat 4 4.0e6 9 - s,c,m,f
g=$(grep "level m " results/N4.log | sed -E 's/.* tr ([0-9.]+\/[0-9.]+) .*/\1/'); echo "stations held for N4g: $g" >> results/done.txt
h H3 "$H3" s,c,m,f; one N4g nlf0416.dat 4 4.0e6 0 "$g" s,c,m,f; h H5 "$H5" s,c,m,f; h H1 "$H1" s,c,m,f
SET="PB_MESH=640,134,5e-7,1.20,80,128" h H3wall "$H3" m; SET="PB_MESH=640,134,5e-7,1.20,80,128" one N4gwall nlf0416.dat 4 4.0e6 0 "$g" m
SET="PB_MESH_TE_DS=1.6667e-4" h H3edge "$H3" m; SET="PB_MESH_TE_DS=1.6667e-4" one N4gedge nlf0416.dat 4 4.0e6 0 "$g" m
TOL=0.01 h H3tight "$H3" m; TOL=0.01 one N4gtight nlf0416.dat 4 4.0e6 0 "$g" m
WALL=3000 h H3x "$H3" x; WALL=3000 one N4gx nlf0416.dat 4 4.0e6 0 "$g" x
echo "ended: run_all $(date '+%F %T')" >> results/done.txt
