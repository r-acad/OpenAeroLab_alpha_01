#!/bin/bash
# run.sh <output folder> [threads] : NACA 0012, Mach 0.15, 6 degrees, Re 3e6, computed transition, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15    # the face flux of Airfoil Lab
export JOB_CASE=naca0012 JOB_TAG=naca0012_6deg_transition JOB_MACH=0.15 JOB_RE=3.0e6 JOB_ALPHA=6
export JOB_TURB=sa JOB_SA_RATIO=3.0 JOB_TRANS=en JOB_NCRIT=9 JOB_EN_RULE=low JOB_LIMITER=unlimited JOB_LEVELS=4,2 JOB_NSTEPS=400,600
julia --startup-file=no --threads="${2:-4}" --project=src solvers/transonic/drive_case.jl
