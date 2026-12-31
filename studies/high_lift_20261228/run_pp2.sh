#!/bin/bash
# run_pp2.sh : the page's own case (NACA 2412 with a control) with predicted and with turbulent flow, each taking the card's lock by itself (worktree cp1, 4f13c53)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp2.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/page_points $T/fx/page_priv2
until grep -aq "^POINT d10s" results/page_points/run.log; do sleep 20; done      # after the first point, which compiles the solver's GPU code once
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/cp1/third_party/JXfoil page_2412.jl $(cygpath -m $T/cp1) c10p:10:4:standard:predicted c20t:20:4:standard:turbulent c10t:10:4:standard:turbulent > results/page_points/run2.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_2412.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run2.log
