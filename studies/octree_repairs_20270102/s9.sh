#!/bin/bash
cd "$(dirname "$0")"; W=$(pwd -W)/../../TEMP_DELETEABLE; export LUDWIG_PRIVATE_ROOT="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT" OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1
S=$W/s9_scratch; rm -rf "$S" "$W/oq_f39"; mkdir -p "$S" "$W/oq_f39"; (cd $W/oq2 && git archive f39c0c9 src/octree_q19 | tar -x -C ../oq_f39)
J="nice -n 10 julia --startup-file=no -t 1"
for w in a c; do $J --project=$W/oq2/src/octree_q19 s9.jl $w "$S"; done
$J --project=$W/oq2/src/octree_q19 s9.jl b "$S" new; $J --project=$W/oq_f39/src/octree_q19 s9.jl b "$S" before
cmp "$S/forces_new.csv" "$S/forces_before.csv" && echo "S9b: forces.csv identical with f39c0c9, $(wc -l < "$S/forces_new.csv") lines, met" || echo "S9b MISSED"
rm -rf "$S" "$W/oq_f39"
