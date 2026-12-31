#!/bin/bash
# chain_control.sh: control of the runs in real time: from the settled steady flow at 11 degrees, no change of angle, 3 chords; a sound march in time keeps lift and drag. Takes its turn at the card as soon as the lock is free.
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400
while read -r model a0 a1 dt tend wall; do n=ctl_${model}_${a1}_dt$dt; while [ -d "$T/GPU_LOCK.d" ]; do sleep 1; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav unsteady.jl $R "$(cygpath -m "$T/lam_s")" requests/cw_plain.toml $model $a0 $a1 $dt $tend $wall > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid unsteady.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')" >> results/done.txt
done <<'LIST'
plain 11 11 0.02 3 400
LIST
echo "control ended $(date '+%F %T')" >> results/done.txt
