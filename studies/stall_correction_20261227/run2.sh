#!/bin/bash
# run2.sh <step> ...: a step is a set of requests/list.txt (A, W_2, B ...) or a sweep (tmr, nlf, naca); worktree st1 with the limiter of equation 15. A batch whose results are all there is not run again.
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/st1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=300
sweep(){ [ -f results/sweep/$1.csv ] || { while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done; bash run_sweep.sh "$@"; sleep 30; }; }
for s in "$@"; do case $s in
 tmr) sweep tmr naca4412 1.52e+06 0 13.87:plain 13.87:0.30 13.87:0.29 13.87:0.28 13.87:griffin;;
 nlf) sweep nlf nlf0416 4.0e+06 0 12:griffin 13:griffin 14:griffin 15:griffin 16:griffin 17:griffin 14:griffin 13:griffin 12:griffin;;
 naca) sweep naca naca4412 3.0e+06 0 12:griffin 13:griffin 14:griffin 15:griffin 16:griffin 17:griffin 18:griffin 15:griffin 14:griffin 13:griffin 12:griffin;;
 *) while read -r n input; do
  miss=0; for f in $(grep '^out' requests/$n.toml | sed 's/.*"\(.*\)"/\1/'); do [ -f "$f" ] || miss=1; done; [ $miss = 0 ] && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav case_run.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/$input.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid case_run.jl $n (st1, eq15) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') $n exit $e" >> results/run.log; sleep 30
 done < <(grep "^$s" requests/list.txt);; esac; done; echo "$(date '+%F %T') finished $*" >> results/run.log
