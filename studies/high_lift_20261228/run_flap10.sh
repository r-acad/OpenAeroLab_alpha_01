#!/bin/bash
# run_flap10.sh : the 50- and 60-degree flaps of the first tunnel with the Spalart-Allmaras model (a check beside rule SA-2, not counted in SA-3); shares the card with run_flap8.sh
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600; echo "$(date '+%F %T') Madrid run_flap10.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; R=$(cygpath -m "$T/sa1")
go(){ julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$1.jls")" $2 > results/hybrid/me_$1$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $1$TAG $2 (sa1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "$1$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt; }
export TAG=_sa XK="PB_TURBULENCE=sa"; go gaw1_50s 0,4,7,8,9,10,11; go gaw1_60 0,2,4,5,6,7; echo "ended: run_flap10 $(date '+%F %T')" >> results/hybrid/done.txt
