#!/bin/bash
# run_flap8.sh : the second tunnel's two flaps (Re 0.62e6) and the first tunnel's 35 degrees with the Spalart-Allmaras model (rest of rule SA-2); after gaw30_g05s_sa of run_flap7.sh, sharing the card with the rest of that queue
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600; echo "$(date '+%F %T') Madrid run_flap8.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; R=$(cygpath -m "$T/sa1")
until grep -q '^gaw30_g05s_sa ended' results/hybrid/done.txt; do sleep 5; done
go(){ julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$1.jls")" $2 > results/hybrid/me_$1$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $1$TAG $2 (sa1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "$1$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt; }
export XK="PB_TURBULENCE=sa"; export RE=0.62e6 TAG=_re062_sa; go gaw1_C1 0,2,4,7,8,9,10,11; go gaw1_B4 0,4,8,10,11,12; unset RE; export TAG=_sa; go gaw1_35 0,4,8,10,11,12; echo "ended: run_flap8 $(date '+%F %T')" >> results/hybrid/done.txt
