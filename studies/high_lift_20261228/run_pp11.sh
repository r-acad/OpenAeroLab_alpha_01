#!/bin/bash
# run_pp11.sh : the page's own mesh, NACA 65(2)-415, control 10 deg, zero incidence, with the stall correction, for the flow picture beside d10s (plain); after c10e has the card (worktree tb4)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp11.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -aq "^POINT c10e" results/page_points/run10.log; do sleep 30; done
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/tb4/third_party/JXfoil page_point_sep.jl $(cygpath -m $T/tb4) d10g:10:0:standard > results/page_points/run11.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_point_sep.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run11.log
