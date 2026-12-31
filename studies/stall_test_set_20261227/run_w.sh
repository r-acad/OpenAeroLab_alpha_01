#!/bin/bash
# run_w.sh <case_model> ...: run_m.sh's sweeps with the correction limited to cells over a wall (Amendment 5): worktree sw1r (759ef4d); takes turns on the card
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/sw1r"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 TR_WALL=300 STARTS=coarse,before
echo "$(date '+%F %T') Madrid run_w.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
for n in "$@"; do [ -f results/sweeps/$n.log ] && { echo "$n: log exists, skipped"; continue; }
  julia --startup-file=no --threads=2 --project=$R/solvers/pbcav_s1030/src/pbcav sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/griffin.toml")" "$(cygpath -m "$PWD/requests_m/$n.toml")" > results/sweeps/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (sw1r) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/sweeps/done.txt; grep "^CASE" results/sweeps/$n.log | cut -c1-120; sleep 20
done; echo "ended: $* $(date '+%F %T')" >> results/sweeps/done.txt
