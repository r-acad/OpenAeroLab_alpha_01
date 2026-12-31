#!/bin/bash
# run_m.sh <case_model> ...: the sweeps of Amendment 1, one after another, with the combined solver (worktree mg1); a sweep whose log says that it ended is not run again
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=300 STARTS=coarse,before
for n in "$@"; do grep -q "^$n exit 0" results/sweeps/done.txt 2>/dev/null && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/griffin.toml")" "$(cygpath -m "$PWD/requests_m/$n.toml")" > results/sweeps/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/sweeps/done.txt; sleep 20
done; echo "ended: $* $(date '+%F %T')" >> results/sweeps/done.txt
