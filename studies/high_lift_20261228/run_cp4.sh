#!/bin/bash
# run_cp4.sh (run_cp2.sh for the NACA 65(2)-415, rules CP5 to CP7) <request>:<input> ...: control-power sweeps with the wall cells drawn together at the hinge (worktree hl1, not to be changed while this runs), one after another; 600 s an angle
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/hl1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 TR_WALL=600 STARTS=coarse,before
echo "$(date '+%F %T') Madrid run_cp4.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
for a in "$@"; do n=${a%%:*}; i=${a##*:}; grep -q "^$n exit 0" results/sweeps/done.txt 2>/dev/null && continue
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav ../stall_test_set_20261227/sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/$i.toml")" "$(cygpath -m "$PWD/requests/$n.toml")" > results/sweeps/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (hl1, $i) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/sweeps/done.txt; sleep 60
done; echo "ended: run_cp4 $(date '+%F %T')" >> results/sweeps/done.txt
