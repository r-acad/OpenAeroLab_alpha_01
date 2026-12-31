#!/bin/bash
# run_lam48.sh : laminar noses at 4 and at 8 degrees from fresh starts (the restart from another incidence is refused); starts when the three processor runs of 02:50 have ended
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda WALL=600 LAM="0.05,0.05;0.10,0.50" TAG=_lamf
echo "$(date '+%F %T') Madrid run_lam48.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until [ "$(cat results/hybrid/me_gaw1_40c_re062.log results/hybrid/me_gaw1_C1c_re062.log results/hybrid/me_gaw1_C1c_re22.log 2>/dev/null | grep -c '^CASE')" -ge 3 ]; do sleep 15; done
for a in 4 8; do julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/gaw1_40f.jls")" $a > results/hybrid/me_gaw1_40f_lamf$a.log 2>&1 < /dev/null & P=$!; sleep 2
  echo "$(date '+%F %T') Madrid run_me.jl gaw1_40f $a _lamf (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; echo "gaw1_40f_lamf$a ended $(date '+%F %T')" >> results/hybrid/done.txt; done
