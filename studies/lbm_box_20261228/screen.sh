#!/bin/bash
# screen.sh <list file> [parallel]: channel runs on the processor, four threads each. Lines: name key=value ...
cd "$(dirname "$0")"; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; E=../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav; CODE=${CODE:-results/code_v1}
echo "$(date '+%F %H:%M:%S') screen.sh $1 bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt; mkdir -p results/logs
one() { n=$1; shift; julia --startup-file=no --threads=${TH:-4} --project=$E $CODE/channel.jl $n "$@" > results/logs/$n.log 2>&1; echo "$n exit $? $(date '+%F %H:%M:%S')" >> results/done.txt; }
export -f one; export E CODE TH; grep -vE '^#|^$' "$1" | xargs -P ${2:-4} -L 1 bash -c 'one "$@"' _; echo "ended: $1 $(date '+%F %H:%M:%S')" >> results/done.txt
