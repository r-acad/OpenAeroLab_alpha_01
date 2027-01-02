#!/bin/bash
# run.sh <output folder> [threads] : RAE 2822, Case 9, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.3,0.3,0.15    # the face flux of Airfoil Lab
export JOB_CASE=case9 JOB_LIMITER=venkat_chord JOB_TAG=rae2822_case9 JOB_RES_TOL=1e-6 JOB_NSTEPS=300,400,1500        # Mach 0.734, 2.79 degrees, Re 6.5e6, transition at 3 %, 1536 x 128 cells
# the finer mesh: export JOB_NFOIL=2304 JOB_NWAKE=384 JOB_NNORMAL=256 JOB_YPLUS=0.35; the other turbulence model: export JOB_TURB=sa
julia --startup-file=no --threads="${2:-8}" --project=src solvers/transonic/drive_case.jl
