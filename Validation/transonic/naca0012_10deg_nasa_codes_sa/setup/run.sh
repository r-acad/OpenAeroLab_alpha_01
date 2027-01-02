#!/bin/bash
# run.sh <output folder> <threads> [angle] : NACA 0012, Mach 0.15, Re 6e6, Spalart-Allmaras, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"; a=${3:-10}
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.3,0.3,0.15    # the face flux of Airfoil Lab
export JOB_CASE=naca0012 JOB_LIMITER=unlimited JOB_ALPHA=$a JOB_TURB=sa JOB_TAG=naca0012_sa_${a}deg JOB_YPLUS=0.25 JOB_NSTEPS=300,400,3000        # turbulent from the nose, 1536 x 128 cells
julia --startup-file=no --threads="${2:-8}" --project=src solvers/transonic/drive_case.jl
