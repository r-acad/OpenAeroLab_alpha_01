#!/bin/bash
# run_30f.sh : 30P-30N on the finer mesh (FINE 1.4, 78 rows, 273,440 cells) at 6 and 21 degrees, else as run_30p.sh; worktree hs1. To be started after the hump runs
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 WALL=2400 RE=5e6 TAG=_sst; echo "$(date '+%F %T') Madrid run_30f.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
R=$(cygpath -m "$T/hs1"); A=6,21
julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_el.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/30p30n_fine.jls")" $A > results/hybrid/me_30p30n_fine_sst.log 2>&1 < /dev/null & P=$!; sleep 2
echo "$(date '+%F %T') Madrid run_el.jl hl_meshes/30p30n_fine $A (hs1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; x=$?; echo "30p30n_fine_sst exit $x ended $(date '+%F %T')" >> results/hybrid/done.txt; echo "ended: run_30f $(date '+%F %T')" >> results/hybrid/done.txt
