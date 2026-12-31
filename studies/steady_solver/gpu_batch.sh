#!/bin/bash
# gpu_batch.sh <new number>: run the jobs of TEMP_DELETEABLE/ss_gpu<number> under one hold of the shared GPU lock (gpu_batch.jl).
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OUTROOT=$T/ss_smoke OPENBLAS_NUM_THREADS=1; W=$1
[ -d $T/ss_gpu$W ] && [ ! -e $T/ss_smoke/gpu$W.out ] || { echo "make $T/ss_gpu$W with its jobs first, with a new number"; exit 1; }
WORKER=$W nohup julia --startup-file=no --threads=4 --project=pbcav/src/pbcav gpu_batch.jl > $T/ss_smoke/gpu$W.out 2>&1 &
j=$!; sleep 1; echo "$(date '+%F %T Madrid') gpu_batch$W julia MSYS $j Windows $(cat /proc/$j/winpid) threads 4 OPENBLAS 1" >> pids.txt
