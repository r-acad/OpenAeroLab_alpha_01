#!/bin/bash
# run.sh <output folder> [threads] : RAE 2822, Case 6, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15    # the face flux of Airfoil Lab
export JOB_CASE=case6 JOB_LIMITER=venkat_chord JOB_TAG=rae2822_case6        # Mach 0.729, 2.31 degrees, Re 6.5e6, transition at 3 %, 1536 x 128 cells
# the angle of the report's own formula: export JOB_ALPHA=2.54; the other turbulence model: export JOB_TURB=sa
julia --startup-file=no --threads="${2:-8}" --project=src solvers/transonic/drive_case.jl
