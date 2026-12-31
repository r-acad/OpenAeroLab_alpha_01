#!/bin/bash
# run.sh <set> ...: the requests of requests/list.txt whose names start with <set>, with case_run.jl and the inputs of the correction study; worktree st1; a batch whose results are all there is not run again
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/st1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=300
for s in "$@"; do case $s in
 *) while read -r n input; do
  miss=0; for f in $(grep '^out' requests/$n.toml | sed 's/.*"\(.*\)"/\1/'); do [ -f "$f" ] || miss=1; done; [ $miss = 0 ] && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav ../stall_correction_20261227/case_run.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/$input.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid case_run.jl $n (st1, test set) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$(date '+%F %T') $n exit $e" >> results/run.log; sleep 30
 done < <(grep "^$s" requests/list.txt);; esac; done; echo "$(date '+%F %T') finished $*" >> results/run.log
