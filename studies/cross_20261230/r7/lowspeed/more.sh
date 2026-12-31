#!/bin/bash
# more.sh <request name> ... : low-speed sweeps of the NACA 0012 with other noses (R7.md, 31 December), one after another, when the card is free
cd "$(dirname "$0")"; V=$PWD/../../..; T=$V/../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=28800 TR_WALL=300 STARTS=coarse,before
for n in "$@"; do while [ -d "$T/GPU_LOCK.d" ]; do sleep 5; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav "$(cygpath -m "$V/stall_test_set_20261227/sweep_m.jl")" $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$V/stall_correction_20261227/inputs/griffin.toml")" "$(cygpath -m "$PWD/$n.toml")" > $n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid r7 sweep_m.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4" >> ../../pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')" | tee -a done.txt; sleep 3; done
