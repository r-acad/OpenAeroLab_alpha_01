#!/bin/bash
# run_30p.sh : 30P-30N at Re 5e6 (cases/30p30n/SOURCE.md, rules S3-6 and S3-7), plain SST, turbulent from the noses; solver: worktree hs1; begins when run_slat2.sh has ended
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 WALL=900 RE=5e6 TAG=_sst; echo "$(date '+%F %T') Madrid run_30p.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^ended: run_slat2" results/hybrid/done.txt; do sleep 20; done
R=$(cygpath -m "$T/hs1"); A=0,6,10,15,18,21,23,25
julia --startup-file=no --threads=3 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_el.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/30p30n.jls")" $A > results/hybrid/me_30p30n_sst.log 2>&1 < /dev/null & P=$!; sleep 2
echo "$(date '+%F %T') Madrid run_el.jl hl_meshes/30p30n_sst $A (hs1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 3 OPENBLAS 1" >> pids.txt; wait $P; x=$?; echo "30p30n_sst exit $x ended $(date '+%F %T')" >> results/hybrid/done.txt; echo "ended: run_30p $(date '+%F %T')" >> results/hybrid/done.txt
