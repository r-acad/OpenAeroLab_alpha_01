#!/bin/bash
# run_flap6.sh : after run_flap5 ("ended: run_flap5" in done.txt): the 50-degree flap with a smooth outline, then the remaining control sweeps
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800; echo "$(date '+%F %T') Madrid run_flap6.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q '^ended: run_flap5' results/hybrid/done.txt; do sleep 10; done
BACKEND=cuda WALL=600 TAG= julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/gaw1_50s.jls")" 0,2,4,5,6,7,8,9 > results/hybrid/me_gaw1_50s.log 2>&1 < /dev/null & P=$!; sleep 2
echo "$(date '+%F %T') Madrid run_me.jl gaw1_50s 0,2,4,5,6,7,8,9 (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "gaw1_50s ended $(date '+%F %T')" >> results/hybrid/done.txt; sleep 60
exec bash run_cp2.sh d30_griffin_h1:h1 d20_plain_h1:h1 d0_plain_h1:h1s d30_plain_h1:h1 d20_griffin_h2:h2
