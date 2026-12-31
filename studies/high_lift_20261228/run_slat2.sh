#!/bin/bash
# run_slat2.sh : replaces run_slat.sh (stopped 29 Dec: turbulence step refused). First the 40 degree flap as a check of the branch's own sweep on the mesh with smoother strip ends,
# then slat, main element and flap (rules S3-1 to S3-5), Re 0.62e6, turbulent from the noses; SST first, then the SA model. Solver: worktree hs1 = branch high-lift, detached. Shares the card with run_cp2.sh, series by series
# go <mesh> <tag> <angles>
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 WALL=600; echo "$(date '+%F %T') Madrid run_slat2.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
R=$(cygpath -m "$T/hs1"); git -C "$R" log --oneline -1 >> pids.txt
go(){ export TAG=$2; julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_el.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/$1.jls")" $3 > results/hybrid/me_$(basename $1)$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_el.jl $1$TAG $3 (hs1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; x=$?; echo "$(basename $1)$TAG exit $x ended $(date '+%F %T')" >> results/hybrid/done.txt; }
export RE=2.2e6; go fx/m4/gaw1_40se _el 0,4,10
export RE=0.62e6; go hl_meshes/slat_E _sst 0,4,8,12,14,15,16,17,18; go hl_meshes/slat_F _sst 0,4,8,10,11,12,13,14; go hl_meshes/slat_D _sst 0,4,8,12,16,18,20,22
export XK="PB_TURBULENCE=sa"; go hl_meshes/slat_E _sa 0,4,8,12,14,16; go hl_meshes/slat_F _sa 0,4,8,10,12,14; unset XK
go hl_meshes/slat_E13 _sst 0,8,14; go hl_meshes/slat_E17 _sst 0,8,14; echo "ended: run_slat2 $(date '+%F %T')" >> results/hybrid/done.txt
