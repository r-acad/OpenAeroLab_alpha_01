#!/bin/bash
# run.sh <output folder> <threads> settled|ramp : NACA 0012, Mach 0.15, Re 6e6, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.3,0.3,0.15    # the face flux of Airfoil Lab
export JOB_CASE=naca0012 JOB_LIMITER=unlimited JOB_YPLUS=0.25 JOB_ALPHA=10        # Mach 0.15, Re 6e6, turbulent from the nose, 1536 x 128 cells
case ${3:-settled} in
  settled) export JOB_TAG=naca0012_10deg JOB_NSTEPS=300,400,3000;;
  ramp) export JOB_TAG=naca0012_ramp JOB_NSTEPS=300,400,2300 JOB_CL_START=100 JOB_MESH_ALPHA=16 JOB_ALPHA_RAMP=14.5:0.1,19.5:0.03;;   # 0.1 degrees every 10 steps up to 14.5, then 0.03 up to 19.5
esac
# the option of this report: export LUDWIG_SST_SEPARATION=griffin2026
julia --startup-file=no --threads="${2:-8}" --project=src solvers/transonic/drive_case.jl
