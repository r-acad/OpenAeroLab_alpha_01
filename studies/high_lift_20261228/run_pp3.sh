#!/bin/bash
# run_pp3.sh : the page's own case (NACA 2412, control +20 deg) with transition given on the upper side at 0.064 and on the lower side at 0.54, just behind the
# laminar separation of the flow itself (0.49), instead of the 0.74 at which the predicted run stood (worktree cp1, 4f13c53)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp3.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/page_points
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/cp1/third_party/JXfoil page_given.jl $(cygpath -m $T/cp1) c20g:20:4:standard:0.064,0.54 > results/page_points/run3.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_given.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run3.log
