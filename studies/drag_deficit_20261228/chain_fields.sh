#!/bin/bash
# chain_fields.sh: the standard model from its settled steady flow at 13.87 degrees with nothing changed, 13 chords, the flow kept every half chord for pictures; after chain_control2.sh and chain_unsteady2.sh
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400
until grep -q "^control2 ended" results/done.txt && grep -q "^unsteady2" results/done.txt; do sleep 10; done
while read -r model a0 a1 dt tend wall; do n=fld_${model}_${a0}_${a1}_dt$dt; while [ -d "$T/GPU_LOCK.d" ]; do sleep 1; done
  julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav unsteady_fields.jl $R "$(cygpath -m "$T/lam_s")" requests/cw_plain.toml $model $a0 $a1 $dt $tend $wall > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid unsteady_fields.jl $n (mg1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$n exit $? $(date '+%F %T')" >> results/done.txt
done <<'LIST'
plain 13.87 13.87 0.02 13 900
LIST
echo "fields ended $(date '+%F %T')" >> results/done.txt
