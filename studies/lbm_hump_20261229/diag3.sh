#!/bin/bash
# diag3.sh <common keys> -- name:key=value,key=value ... : several runs of diag.jl side by side on the processor, 3 threads each
cd "$(dirname "$0")"; E=$(cygpath -m $PWD/../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav); export OPENBLAS_NUM_THREADS=1; C=(); while [ "$1" != "--" ]; do C+=("$1"); shift; done; shift
echo "$(date '+%F %T') Madrid diag3.sh $* (processor, 3 threads each) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
for a in "$@"; do n=${a%%:*}; k=${a#*:}; julia --startup-file=no --threads=3 --project=$E diag.jl $n "${C[@]}" ${k//,/ } > results/logs/$n.log 2>&1 & done; wait
for a in "$@"; do n=${a%%:*}; echo "== $a"; grep -vE "^ \[|@ |Stack" results/logs/$n.log | cut -c1-330 | tail -3; done; date +%T
