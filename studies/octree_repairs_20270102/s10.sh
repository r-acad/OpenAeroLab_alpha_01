#!/bin/bash
# usage: s10.sh <tree under TEMP_DELETEABLE> <name> <threads> <a|b|c|e> [...]
cd "$(dirname "$0")"; W=$(pwd -W)/../../TEMP_DELETEABLE; export LUDWIG_PRIVATE_ROOT="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT" OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1
TR=$1; N=$2; TH=$3; shift 3
for w in "$@"; do nice -n 10 julia --startup-file=no -t $TH --project=$W/$TR/src/octree_q19 s10.jl $w "$W/s10_fields" $N 2>&1 | grep -v "^\["; done
