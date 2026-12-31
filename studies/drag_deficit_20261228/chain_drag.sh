#!/bin/bash
# chain_drag.sh <request> ...: the drag study's runs, one after another, between those of ../stall_test_set_20261227/chain_l6.sh (the lock keeps them apart); same solver mg1, same driver
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); D=$PWD/../stall_test_set_20261227; export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 STARTS=coarse,before TR_WALL=300
for n in "$@"; do grep -q "^$n exit 0" results/done.txt 2>/dev/null && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 2; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav "$(cygpath -m "$D/sweep_m.jl")" $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/griffin.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/done.txt; sleep 5
done; echo "ended: $* $(date '+%F %T')" >> results/done.txt
