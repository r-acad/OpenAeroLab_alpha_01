#!/bin/bash
# chain_unsteady.sh: waits for the end of chain_drag.sh, then the runs in real time (unsteady.jl), one after another: plain at 13.87 from 13 degrees with two step sizes, the correction at 13.87, plain at 17 from 16
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; until grep -q "^ended:" results/done.txt 2>/dev/null; do sleep 15; done
while read -r model a0 a1 dt tend wall; do n=u_${model}_${a1}_dt$dt; grep -q "^$n exit 0" results/done.txt && continue; while [ -d "$T/GPU_LOCK.d" ]; do sleep 2; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav unsteady.jl $R "$(cygpath -m "$T/lam_s")" requests/cw_plain.toml $model $a0 $a1 $dt $tend $wall > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid unsteady.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')" >> results/done.txt; sleep 5
done <<'LIST'
plain 13 13.87 0.02 20 900
griffin 13 13.87 0.02 20 900
plain 16 17 0.02 30 1200
plain 13 13.87 0.01 10 900
LIST
echo "unsteady ended $(date '+%F %T')" >> results/done.txt
