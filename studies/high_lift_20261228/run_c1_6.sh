#!/bin/bash
# run_c1_6.sh : second tunnel, 40 degrees, the one incidence that did not settle (6 degrees), from the settled flow at 4 degrees; waits for the card itself
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 BACKEND=cuda RE=0.62e6 TAG=_re062c WALL=900 FROM=$(cygpath -m "$T/hl_meshes/gaw1_C1_re062b_+04.00.flow")
julia --startup-file=no --threads=2 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/gaw1_C1.jls")" 5,6 > results/hybrid/me_gaw1_C1_re062c.log 2>&1 < /dev/null & P=$!; sleep 2
echo "$(date '+%F %T') Madrid run_me.jl gaw1_C1 5,6 _re062c (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2 OPENBLAS 1" >> pids.txt; wait $P; echo "gaw1_C1_re062c exit $? $(date '+%F %T')" >> results/hybrid/done.txt
