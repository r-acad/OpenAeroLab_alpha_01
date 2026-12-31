#!/bin/bash
# run_pp6.sh : the page's own case (NACA 2412, control +20 and +10 deg) with the predicted transition that also reads the wall friction (worktree tb2, branch transition-bubble-reviewed: the version corrected after the review)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp6.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/page_points
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/tb2/third_party/JXfoil page_friction.jl $(cygpath -m $T/tb2) c20h:20:4:standard:9 > results/page_points/run6.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_friction.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run6.log
