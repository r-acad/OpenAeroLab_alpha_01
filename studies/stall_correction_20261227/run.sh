#!/bin/bash
# run.sh <set> ... : the requests of list.txt whose names start with <set>, with the solver of worktree st1, one batch after another; a batch whose results are all there is not run again
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/st1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=300
for s in "$@"; do while read -r n input; do
  miss=0; for f in $(grep '^out' requests/$n.toml | sed 's/.*"\(.*\)"/\1/'); do [ -f "$f" ] || miss=1; done; [ $miss = 0 ] && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav ../laminar_design_20261226/judge_run.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/$input.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid judge_run.jl $n (st1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$(date '+%F %T') $n exit $?" >> results/run.log; sleep 30
done < <(grep "^$s" requests/list.txt); done; echo "$(date '+%F %T') done $*" >> results/run.log
