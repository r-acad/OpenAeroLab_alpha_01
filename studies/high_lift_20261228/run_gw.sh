#!/bin/bash
# run_gw.sh <name:aileron:start:stop:step:separation> ... : sweeps of the GA(W)-1 with its aileron as the page makes them (page_gaw1.jl; worktree tb4 = 1901afc, whose page and low-speed solver are those of main ea042cf; not to be changed while this runs), one after another; takes turns on the card
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_gw.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=2 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=28800
for j in "$@"; do n=${j%%:*}; [ -f results/page_points/gw_$n.log ] && { echo "$n: log exists, skipped"; continue; }
  julia --startup-file=no --threads=2 --project=$T/tb4/third_party/JXfoil page_gaw1.jl $(cygpath -m $T/tb4) $j > results/page_points/gw_$n.log 2>&1 < /dev/null &
  P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_gaw1.jl $n (tb4) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')"; grep -a "^POINT\|^SWEEP" results/page_points/gw_$n.log; sleep 20; done
