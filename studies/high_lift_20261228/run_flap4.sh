#!/bin/bash
# run_flap4.sh : the flap runs that come before the control sweeps. Starts when the second tunnel's cases have ended (fifth "ended: run_me" in done.txt), while the 60-degree flap holds the card; each run waits for the card itself, so that it is served before run_cp2.sh. The finer mesh through the largest lift (rule S2-3), the 35- and 50-degree flaps, and the stress-limit constant 0.355 (diagnosis only) at 40 degrees
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda
echo "$(date '+%F %T') Madrid run_flap4.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until [ "$(grep -c '^ended: run_me' results/hybrid/done.txt)" -ge 5 ]; do sleep 20; done; sleep 90
go(){ julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$1.jls")" $2 > results/hybrid/me_$1$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $1 $2 $TAG (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; (while kill -0 $P 2>/dev/null; do sleep 5; done; echo "$1$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt) & sleep 30; }
TAG=_peak WALL=1200 FROM=$(cygpath -m "$T/hl_meshes/gaw1_40g_+00.00.flow") go gaw1_40g 5,9,10,11
TAG= WALL=600 go gaw1_35 0,4,6,8,10,11,12,13
TAG=_a355 WALL=600 A1=0.355 go gaw1_40f 0,4,8,9,10,11
wait; TAG= WALL=600 go gaw1_50 0,2,4,5,6,7,8,9; wait; echo "ended: run_flap4 $(date '+%F %T')" >> results/hybrid/done.txt
