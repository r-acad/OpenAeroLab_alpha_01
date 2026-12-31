#!/bin/bash
# run_flow2.sh <first number> <case> <case> ...: the flow test of STUDY_LOG.md section 4, one process and one hold of the GPU lock per mesh, so that other jobs get their turn between them; cap 1800 s a run (900 s was too short for Fine)
cd "$(dirname "$0")"; UI=$(cygpath -m "$(realpath ../../TEMP_DELETEABLE/ui1)"); PR=$(cygpath -m "$(realpath ../..)"); export OPENBLAS_NUM_THREADS=1; n=$1; shift
for c in "$@"; do while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done
  julia --startup-file=no --threads=2 --project=$UI/solvers/pbcav_s1030/src/pbcav flow.jl $UI $PR flow $c > flow_c$n.out 2>&1 & p=$!
  echo "$(date '+%F %T') Madrid flow c$n julia MSYS $p Windows $(cat /proc/$p/winpid) $c" >> pids.txt; wait $p; echo "$(date '+%F %T') flow c$n exit $?" >> pids.txt; n=$((n+1)); sleep 45; done
grep -h "^CASE" flow_*.out
