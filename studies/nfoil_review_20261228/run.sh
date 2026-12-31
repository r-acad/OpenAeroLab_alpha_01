#!/bin/bash
# run.sh: all polars of list.txt, four at a time, one thread each
cd <workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/validation/nfoil_review_20261228; export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1
xargs -P 4 -L 1 bash -c 'timeout 2400 julia --startup-file=no --project=<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/ext_nfoil_jx/JXfoil polar.jl "$@" >> results/log.txt 2>&1; echo "$* exit $? $(date "+%F %T")" >> results/done.txt' _ < list.txt
echo "ended $(date "+%F %T")" >> results/done.txt
