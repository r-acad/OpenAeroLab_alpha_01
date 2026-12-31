#!/bin/bash
# run_fr.sh <job/friction> ... : page_case.jl jobs with the wall friction read from the first step (friction on) or as the page does it (auto), from the detached worktree sw1r (not to be changed while this runs), one after another; takes turns on the card
#   job: name:section:angle:alpha:resolution:transition:separation
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_fr.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=2 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=28800
for q in "$@"; do f=${q##*/}; j=${q%/*}; n=${j%%:*}
  [ -f results/page_points/fr_$n.log ] && { echo "$n: log exists, skipped"; continue; }
  FRICTION=$f julia --startup-file=no --threads=2 --project=$T/sw1r/third_party/JXfoil page_case.jl $(cygpath -m $T/sw1r) $j > results/page_points/fr_$n.log 2>&1 < /dev/null &
  P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_case.jl $n friction $f (sw1r) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')"; grep -a "^POINT" results/page_points/fr_$n.log; sleep 20; done
