#!/bin/bash
# workers.sh <new numbers...>: ask every running warm worker to stop through its inbox, then start new ones (they load the current solver files).
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OUTROOT=$T/ss_smoke OPENBLAS_NUM_THREADS=1
for d in $T/ss_inbox*; do touch $d/STOP; done
for W in "$@"; do
  [ -e $T/ss_inbox$W ] && { echo "worker number $W was used before"; exit 1; }
  mkdir $T/ss_inbox$W; WORKER=$W nohup julia --startup-file=no --threads=8 --project=pbcav/src/pbcav server.jl > $T/ss_smoke/worker$W.out 2>&1 &
  j=$!; sleep 1; echo "$(date '+%F %T Madrid') worker$W julia MSYS $j Windows $(cat /proc/$j/winpid) threads 8 OPENBLAS 1" >> pids.txt
done
