#!/bin/bash
# run_flap5.sh : smooth outlines (FAIR=15): the 40-degree flap at 0, 4, 10 (rule F-1), then the 30 % flap at 35 degrees with slots of 3, 5 and 2 % (rules S2-7 to S2-9). Each run waits for the card itself; the next one is started 60 s before the card can be free, so that it is already waiting
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600 TAG=
echo "$(date '+%F %T') Madrid run_flap5.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
go(){ julia --startup-file=no --threads=2 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$1.jls")" $2 > results/hybrid/me_$1.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $1 $2 (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2 OPENBLAS 1" >> pids.txt; (while kill -0 $P 2>/dev/null; do sleep 3; done; echo "$1 ended $(date '+%F %T')" >> results/hybrid/done.txt) & }
go gaw1_40s 0,4,10; sleep 90; go gaw30_g03s 0.1,5.3,10.4; sleep 90; go gaw30_g05s 0.1,5.3,10.4; sleep 90; go gaw30_g02s 0.1,5.3,10.4; wait; echo "ended: run_flap5 $(date '+%F %T')" >> results/hybrid/done.txt
for m in gaw1_40s gaw30_g03s gaw30_g05s gaw30_g02s; do grep -a '^CASE' results/hybrid/me_$m.log | cut -c1-200; done
