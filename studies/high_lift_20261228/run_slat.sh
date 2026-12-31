#!/bin/bash
# run_slat.sh : after run_flap9: slat, main element and flap (rules S3-1 to S3-5), Re 0.62e6, turbulent from the noses; SST first, then the SA model; shares the card with run_cp2.sh series by series
# go <layout> <tag> <angles> [<angle of the series before, whose last flow it continues>]
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600 RE=0.62e6; echo "$(date '+%F %T') Madrid run_slat.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q '^ended: run_flap9' results/hybrid/done.txt; do sleep 5; done
R=$(cygpath -m "$T/sa1")
go(){ export TAG=$2; unset FROM; [ -n "$4" ] && [ -f "$T/hl_meshes/$1${2%_top}_$4.flow" ] && export FROM=$(cygpath -m "$T/hl_meshes/$1${2%_top}_$4.flow")
  julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$1.jls")" $3 > results/hybrid/me_$1$TAG.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl $1$TAG $3 (sa1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "$1$TAG ended $(date '+%F %T')" >> results/hybrid/done.txt; }
go slat_E _sst 0,4,8,12,14; go slat_F _sst 0,4,8,10; go slat_E _sst_top 15,16,17,18 +14.00; go slat_F _sst_top 11,12,13,14 +10.00; go slat_D _sst 0,4,8,12,16; go slat_D _sst_top 18,20,22 +16.00
export XK="PB_TURBULENCE=sa"; go slat_E _sa 0,4,8,12,14,16; go slat_F _sa 0,4,8,10,12,14; unset XK
go slat_E13 _sst 0,8,14; go slat_E17 _sst 0,8,14; echo "ended: run_slat $(date '+%F %T')" >> results/hybrid/done.txt
