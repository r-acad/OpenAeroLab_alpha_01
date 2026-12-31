#!/bin/bash
# run_pp.sh : four points of the NACA 65(2)-415 on the page's own mesh (worktree cp1, 4f13c53), each taking the card's lock by itself
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/page_points
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/cp1/third_party/JXfoil page_point.jl $(cygpath -m $T/cp1) d10s:10:0:standard d10f:10:0:fine d0s:0:0:standard d20s:20:0:standard > results/page_points/run.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_point.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run.log
