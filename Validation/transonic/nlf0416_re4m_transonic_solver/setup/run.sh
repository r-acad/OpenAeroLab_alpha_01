#!/bin/bash
# run.sh <output folder> <threads> <angle> : NLF(1)-0416, Mach 0.10, Re 4e6, computed transition, with the transonic solver of this repository. Run it from the repository's folder.
set -e; out=${1:?output folder}; mkdir -p "$out"; here=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15    # the face flux of Airfoil Lab
export JOB_CASE=naca0012 JOB_FOIL_FILE="$(cygpath -m "$here/nlf0416.dat" 2>/dev/null || echo "$here/nlf0416.dat")" JOB_TAG=nlf0416_${3:-0}deg JOB_MACH=0.10 JOB_RE=4.0e6 JOB_ALPHA=${3:-0}    # the case name only sets defaults; the section is the file's
export JOB_TURB=sa JOB_SA_RATIO=3.0 JOB_TRANS=en JOB_NCRIT=5 JOB_EN_RULE=low JOB_EN_SETTLE=rest JOB_LIMITER=unlimited JOB_LEVELS=4,2 JOB_NSTEPS=160,1500 JOB_RES_TOL=1e-6
julia --startup-file=no --threads="${2:-4}" --project=src solvers/transonic/drive_case.jl
