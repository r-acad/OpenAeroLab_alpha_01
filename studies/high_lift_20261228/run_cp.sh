#!/bin/bash
# run_cp.sh <name> ...: control-power sweeps, one after another, after the last deciding channel run (w_c2) of the lattice-Boltzmann box; solver of the stall test set (worktree mg1, not changed)
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=300 STARTS=coarse,before
echo "$(date '+%F %T') Madrid run_cp.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^w_c2 exit" ../lbm_box_20261228/results/done.txt; do sleep 20; done
for n in "$@"; do grep -q "^$n exit 0" results/sweeps/done.txt 2>/dev/null && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav ../stall_test_set_20261227/sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/griffin.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/sweeps/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/sweeps/done.txt; sleep 90
done; echo "ended: $* $(date '+%F %T')" >> results/sweeps/done.txt
