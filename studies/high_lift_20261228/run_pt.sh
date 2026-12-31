#!/bin/bash
# run_pt.sh <worktree> <job> ... : page_case.jl jobs from a worktree in TEMP_DELETEABLE (not to be changed while this runs), nothing overridden, one after another; each takes the shared card lock itself
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; W=$T/$1; shift; echo "$(date '+%F %T') Madrid run_pt.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt; unset FRICTION; mkdir -p $T/fx/page_priv
export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=2 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=28800
for j in "$@"; do n=${j%%:*}; [ -f results/page_points/pt_$n.log ] && { echo "$n: log exists, skipped"; continue; }
  julia --startup-file=no --threads=2 --project=$W/third_party/JXfoil page_case.jl $(cygpath -m $W) $j > results/page_points/pt_$n.log 2>&1 < /dev/null &
  P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_case.jl $n ($(basename $W)) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')"; grep -a "^POINT" results/page_points/pt_$n.log; done
