#!/bin/bash
# verify.sh <section set>:<point> ...: the scan's shapes in Airfoil Lab's low-speed solver (Fine mesh, turbulent from 0.01 c), at the model's angle for the required lift and d either side; one GPU job at a time, the lock given back between them
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/lam1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 TR_WALL=900
RE=(0 3.5e6 5.0e6 6.0e6 4.0e6 6.0e6 8.0e6); free(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; }
for q in "$@"; do n=${q%:*}; p=${q#*:}; a=$(awk -v p=$p -v re=${RE[$p]} '$1==p{printf "%s:%s:0:0.01/0.01,%s:%s:0:0.01/0.01,%s:%s:0:0.01/0.01",$3,re,$2,re,$4,re}' sections/$n/cases.txt); free
  julia --startup-file=no --project=$R/solvers/pbcav_s1030/src/pbcav ../laminar_transition/tr_runs.jl $R "$(cygpath -m "$T/lam_s")" ../ac75_third_opinion/fine.toml "$(cygpath -m "$V/sections/$n/p$p.dat")" "$(cygpath -m "$V/results/${n}_p$p")" "$a" > results/${n}_p$p.txt 2>&1 & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid tr_runs ${n}_p$p julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$(date '+%F %T') ${n}_p$p exit $?" >> results/verify.log; sleep 45; done
