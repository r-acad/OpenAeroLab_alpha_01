#!/bin/bash
# run_flow.sh: the flow test of STUDY_LOG.md section 4, one process per section (each holds the GPU lock for its own meshes only), after the hydrofoil check has finished
cd "$(dirname "$0")"; UI=$(cygpath -m "$(realpath ../../TEMP_DELETEABLE/ui1)"); PR=$(cygpath -m "$(realpath ../..)"); export OPENBLAS_NUM_THREADS=1
[ -n "$WAITFOR" ] && until grep -q "$WAITFOR" ../ac75_third_opinion/results/chain.txt; do sleep 20; done
n=0; for set in "$@"; do n=$((n+1)); while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done
  julia --startup-file=no --threads=2 --project=$UI/solvers/pbcav_s1030/src/pbcav flow.jl $UI $PR flow $set > flow_$n.out 2>&1 & p=$!
  echo "$(date '+%F %T') Madrid flow $n julia MSYS $p Windows $(cat /proc/$p/winpid) $set" >> pids.txt; wait $p; echo "$(date '+%F %T') flow $n exit $?" >> pids.txt; sleep 30; done
grep -h "^CASE" flow_*.out
