#!/bin/bash
# run_flap9.sh : after run_flap8: the 2 % slot with the Spalart-Allmaras model (rest of rule SA-2), then the published stall correction with SST on two flaps (rule SC-M1)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600; echo "$(date '+%F %T') Madrid run_flap9.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q '^ended: run_flap8' results/hybrid/done.txt; do sleep 5; done
go(){ R=$(cygpath -m "$T/$1"); julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$2.jls")" $3 > results/hybrid/me_$2$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $2$TAG $3 ($1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "$2$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt; }
export TAG=_sa XK="PB_TURBULENCE=sa"; go sa1 gaw30_g02s 0.1,5.3,10.4
export TAG=_gr XK="PB_SST_SEPARATION=griffin2026"; go me1 gaw1_40s 0,4,8,10,12,13; go me1 gaw30_g03s 0.1,5.3,10.4,12.7; echo "ended: run_flap9 $(date '+%F %T')" >> results/hybrid/done.txt
