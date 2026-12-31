#!/bin/bash
# run_pp15.sh : the user's case (NACA 2412, control 10 deg, 4 deg incidence) with the stall correction, as the page makes it (c10v) and with the wall friction read from the first step (c10vf); branch transition-keep-rest (worktree tr4, fc52740): a march out of steps goes back to its nearest converged flow, and every rest is printed; takes turns on the card
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; echo "$(date '+%F %T') Madrid run_pp15.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w $T/fx/page_priv) AIRFOIL_GPU_LOCK_DIR=$(cygpath -w $T/GPU_LOCK.d) AIRFOIL_GPU_LOCK_MAX_WAIT=18000
for c in c10v: c10vf:on; do n=${c%%:*}; [ -n "${c##*:}" ] && export FRICTION=${c##*:}
  julia --startup-file=no --threads=2 --project=$T/tr4/third_party/JXfoil page_case.jl $(cygpath -m $T/tr4) $n:2412:10:4:standard:-:corrected > results/page_points/run15_$n.log 2>&1 < /dev/null &
  P=$!; sleep 1; echo "$(date '+%F %T') Madrid page_case.jl $n (tr4) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; echo "$n exit $? $(date +%T)"; grep -a "^POINT" results/page_points/run15_$n.log; done
