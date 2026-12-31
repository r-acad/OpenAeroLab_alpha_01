#!/bin/bash
# run_sw.sh <job> ... : page cases with the stall correction acting only over a wall (branch separation-over-wall, detached worktree sw1r; not to be changed while this runs), one after another; takes turns on the card
#   page_case.jl jobs: C/name:section:angle:alpha:resolution:transition:separation ; page_gaw1.jl sweeps: G/name:aileron:start:stop:step:separation
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_sw.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=2 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=28800
for q in "$@"; do k=${q%%/*}; j=${q#*/}; n=${j%%:*}; s=page_case.jl; [ "$k" = G ] && s=page_gaw1.jl
  [ -f results/page_points/sw_$n.log ] && { echo "$n: log exists, skipped"; continue; }
  julia --startup-file=no --threads=2 --project=$T/sw1r/third_party/JXfoil $s $(cygpath -m $T/sw1r) $j > results/page_points/sw_$n.log 2>&1 < /dev/null &
  P=$!; sleep 1; echo "$(date '+%F %T') Madrid $s $n (sw1r) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')"; grep -a "^POINT\|^SWEEP" results/page_points/sw_$n.log; sleep 20; done
