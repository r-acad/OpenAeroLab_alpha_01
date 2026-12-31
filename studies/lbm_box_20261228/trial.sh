#!/bin/bash
# trial.sh <list> [parallel] [threads]: short channel runs with settings from the environment. Lines: name|ENV=... ENV=...|key=value ...
cd "$(dirname "$0")"; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; E=../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav; CODE=${CODE:-.}; TH=${3:-2}
echo "$(date '+%F %H:%M:%S') trial.sh $1 bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
one() { IFS='|' read -r n e a <<< "$1"; env $e julia --startup-file=no --threads=$TH --project=$E $CODE/channel.jl $n $a > results/logs/$n.log 2>&1; echo "$n exit $? $(date '+%F %H:%M:%S')" >> results/done.txt; }
export -f one; export E CODE TH; grep -vE '^#|^$' "$1" | tr '\n' '\0' | xargs -0 -P ${2:-6} -n 1 bash -c 'one "$1"' _; echo "ended: $1 $(date '+%F %H:%M:%S')" >> results/done.txt
