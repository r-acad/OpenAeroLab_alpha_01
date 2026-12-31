#!/bin/bash
# run_pp13.sh : the user's case (NACA 2412, control 10 deg, 4 deg incidence) with the stall correction and the wall friction read from the first step (c10s, pressure alone in the end, kept a false bubble on the lower side and did not settle); worktree tb4 = 1901afc; takes turns on the card
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp13.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
export FRICTION=on OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
julia --startup-file=no --threads=2 --project=$T/tb4/third_party/JXfoil page_case.jl $(cygpath -m $T/tb4) c10sf:2412:10:4:standard:-:corrected > results/page_points/run13.log 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_case.jl julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run13.log
