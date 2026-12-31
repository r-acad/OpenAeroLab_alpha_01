#!/bin/bash
# run_pp10.sh : the page's own case (NACA 2412, control +20 and +10 deg), nothing set by the study, on the version that takes up the wall friction only when the stations find no rest (worktree tb4, branch transition-friction-auto-4); third form: when the march is stuck, or as a trial at the end of the coarse start; rule 2 in the plan log, 29 Dec 23:38
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp10.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/page_points
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/tb4/third_party/JXfoil page_auto.jl $(cygpath -m $T/tb4) c20e:20:4:standard c10e:10:4:standard > results/page_points/run10.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_auto.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run10.log
