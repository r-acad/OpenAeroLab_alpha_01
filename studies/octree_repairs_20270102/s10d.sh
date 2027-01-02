#!/bin/bash
# s10d.sh: rule S10d (sphere, two levels, 64 bit, 30 steps, without and with the eddy model: same forces on both trees) and S10e (time per step). usage: s10d.sh <new tree> <tree before>
cd "$(dirname "$0")"; W=$(pwd -W)/../../TEMP_DELETEABLE; export LUDWIG_PRIVATE_ROOT="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT" OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1
S=$W/s10d_scratch; rm -rf "$S"; mkdir -p "$S"
for m in none wale; do sed "s/^  precision: f64/  precision: f64\n  numerics: {sgs: $m}/" s9.jl > "$S/case_$m.jl"; for t in "$1 new" "$2 before"; do set -- "$1" "$2" $t; nice -n 10 julia --startup-file=no -t 1 --project=$W/$3/src/octree_q19 "$S/case_$m.jl" b "$S/$m" $4; done
  cmp "$S/$m/forces_new.csv" "$S/$m/forces_before.csv" && echo "S10d, eddy model $m: forces.csv identical, $(wc -l < "$S/$m/forces_new.csv") lines, met" || echo "S10d, eddy model $m: MISSED"; done
