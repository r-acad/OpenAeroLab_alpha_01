#!/bin/bash
# run_flap7.sh (replaces run_flap6.sh): after run_flap5: the flaps with the Spalart-Allmaras model (rules SA-2, SA-3; worktree sa1), then with SST the 3 % slot past its largest lift and the 50-degree flap, then the control sweeps
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600; echo "$(date '+%F %T') Madrid run_flap7.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q '^ended: run_flap5' results/hybrid/done.txt; do sleep 5; done
go(){ R=$(cygpath -m "$T/$1"); julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$2.jls")" $3 > results/hybrid/me_$2$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $2$TAG $3 ($1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "$2$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt; }
export TAG=_sa XK="PB_TURBULENCE=sa"; go sa1 gaw1_40s 0,4,8,10,11,12,13; go sa1 gaw30_g03s 0.1,5.3,10.4,12.7; go sa1 gaw30_g05s 0.1,5.3,10.4
export TAG=_top XK=; go me1 gaw30_g03s 11.5,12.7; export TAG=; go me1 gaw1_50s 0,2,4,5,6,7,8,9; echo "ended: run_flap7 $(date '+%F %T')" >> results/hybrid/done.txt; sleep 60
exec bash run_cp2.sh d30_griffin_h1:h1 d20_plain_h1:h1 d0_plain_h1:h1s d30_plain_h1:h1 d20_griffin_h2:h2
