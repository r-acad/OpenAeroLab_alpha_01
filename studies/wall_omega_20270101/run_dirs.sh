#!/bin/bash
# run_dirs.sh : PLAN.md, the second error: Fine refined in one direction only, with the corrected wall
M="$(cd "$(dirname "$0")/../mesh_family_20270101" && pwd)"; cd "$M" || exit 1; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/wo1"); S=$(cygpath -m "$PWD/sections"); n=H3_corr_dir
SET="PB_WALL_OMEGA=corrected" julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_dir.jl $R "$(cygpath -m "$T/lam_s")" "$S/p3.dat" $n -0.293 1.027e7 0 0.01/0.01 n,t,k > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
echo "$(date '+%F %T') Madrid run_dir.jl $n (wo1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; grep -E "^CASE|ERROR" results/$n.log | cut -c1-330
