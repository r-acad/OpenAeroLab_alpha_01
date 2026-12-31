#!/bin/bash
# run_queue.sh <number=case> ...: the flow cases of STUDY_LOG sections 4 and 6 in one queue (replaces the two run_flow2.sh loops, 26 Dec 01:57); 150 s between cases, so that a job which looks at the GPU lock every 60 s gets its turn
cd "$(dirname "$0")"; UI=$(cygpath -m "$(realpath ../../TEMP_DELETEABLE/ui1)"); PR=$(cygpath -m "$(realpath ../..)"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400
while [ $(for f in 5 33; do grep -l "^CASE" flow_c$f.out 2>/dev/null; done | wc -l) -lt 2 ]; do sleep 10; done; sleep 150
for a in "$@"; do n=${a%%=*}; c=${a#*=}; while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done
  julia --startup-file=no --threads=2 --project=$UI/solvers/pbcav_s1030/src/pbcav flow.jl $UI $PR flow $c > flow_c$n.out 2>&1 & p=$!; sleep 0.5
  echo "$(date '+%F %T') Madrid flow c$n julia MSYS $p Windows $(cat /proc/$p/winpid) $c" >> pids.txt; wait $p; echo "$(date '+%F %T') flow c$n exit $?" >> pids.txt; sleep 150; done
echo "$(date '+%F %T') run_queue done" >> pids.txt
