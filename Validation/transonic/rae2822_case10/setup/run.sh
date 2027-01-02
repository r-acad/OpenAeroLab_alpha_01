#!/bin/bash
# run.sh <output folder> [threads] : RAE 2822, Case 10, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.3,0.3,0.15    # the face flux of Airfoil Lab
export JOB_CASE=case10 JOB_LIMITER=venkat_chord JOB_TAG=rae2822_case10 JOB_RES_TOL=1e-6 JOB_NSTEPS=300,400,1500 JOB_MACH=${JOB_MACH:-0.750}        # Mach 0.750, 2.81 degrees, Re 6.2e6, transition at 3 %, 1536 x 128 cells
# the Mach number often used for this case: export JOB_MACH=0.754 before the command; a finer mesh: export JOB_NFOIL=2304 JOB_NWAKE=384 JOB_NNORMAL=256 JOB_YPLUS=0.35
julia --startup-file=no --threads="${2:-8}" --project=src solvers/transonic/drive_case.jl
