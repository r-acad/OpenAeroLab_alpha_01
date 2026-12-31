#!/bin/bash
# chain_control2.sh: (1, 2) is the settled steady flow at 13.87 degrees stable in real time when nothing is changed? (3) the sudden change from 13 to 13.87, followed for 36 chords instead of 16: does the swing repeat? Takes its turn at the card as soon as the lock is free.
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400
while read -r model a0 a1 dt tend wall; do n=ct2_${model}_${a0}_${a1}_dt$dt; while [ -d "$T/GPU_LOCK.d" ]; do sleep 1; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav unsteady.jl $R "$(cygpath -m "$T/lam_s")" requests/cw_plain.toml $model $a0 $a1 $dt $tend $wall > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid unsteady.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')" >> results/done.txt
done <<'LIST'
plain 13.87 13.87 0.02 20 900
griffin 13.87 13.87 0.02 20 900
plain 13 13.87 0.02 36 1750
LIST
echo "control2 ended $(date '+%F %T')" >> results/done.txt
