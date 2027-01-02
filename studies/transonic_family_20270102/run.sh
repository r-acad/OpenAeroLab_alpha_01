#!/bin/bash
# run.sh <name> <threads> [KEY=VALUE ...] : one calculation of the family or of its band; the public driver of the detached checkout, started through levels.jl (surface of every level)
HERE="$(cd "$(dirname "$0")" && pwd -W)"; PR="$(cd "$HERE/../.." && pwd -W)"; TREE="$PR/TEMP_DELETEABLE/tf1"; N=$1; TH=$2; shift 2
[ -e "$HERE/results/$N/summary.toml" ] && { echo "$N is there already"; exit 0; }
echo "$(date '+%F %T') Madrid $N MSYS $$ threads $TH $*" >> "$HERE/pids.txt"
cd "$TREE" && git rev-parse HEAD > "$HERE/logs/$N.commit" && git status --short | head -3 >> "$HERE/logs/$N.commit"
env OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$HERE/results" JOB_TAG=$N LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.15,0.15,0.15 \
  JOB_CASE=case9 JOB_LIMITER=venkat_chord JOB_MESH_NODES="$HERE/results/mesh_finest.jls" JOB_NFOIL=2304 JOB_NWAKE=384 JOB_NNORMAL=256 JOB_RES_TOL=1e-6 JOB_LOAD_TOLS=1e-5,1e-5,1e-5 JOB_NSTEPS=600,800,600 "$@" \
  nice -n 5 julia --startup-file=no --threads=$TH --project=src "$HERE/../transonic_cases_20270101/levels.jl" "$TREE/solvers/transonic/drive_case.jl" > "$HERE/logs/$N.log" 2>&1; rc=$?
echo "$(date "+%F %T") Madrid $N ended with $rc" >> "$HERE/pids.txt"
