#!/bin/bash
# mesh_family.sh <output folder> [threads] [KEY=VALUE ...] : RAE 2822, Case 9, on three meshes that are alike everywhere. Run it from the repository's folder.
# The other turbulence model: JOB_TURB=sa; the tunnel's printed Mach number: JOB_MACH=0.730; another angle: JOB_ALPHA=2.89. Only the two coarser meshes: JOB_LEVELS=4,2 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.15,0.15
set -e; out=${1:?output folder}; threads=${2:-8}; shift; [ $# -gt 0 ] && shift; mkdir -p "$out"; out="$(cd "$out" && (pwd -W 2>/dev/null || pwd))"; here="$(dirname "$0")"
[ -e "$out/mesh_finest.jls" ] || julia --startup-file=no --project=src "$here/mesh_family.jl" "$out/mesh_finest.jls"
env OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS="$out" LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.15,0.15,0.15 \
  JOB_CASE=case9 JOB_LIMITER=venkat_chord JOB_TAG=rae2822_case9_family JOB_MESH_NODES="$out/mesh_finest.jls" JOB_NFOIL=2304 JOB_NWAKE=384 JOB_NNORMAL=256 \
  JOB_RES_TOL=1e-6 JOB_LOAD_TOLS=1e-5,1e-5,1e-5 JOB_NSTEPS=600,800,600 "$@" julia --startup-file=no --threads="$threads" --project=src solvers/transonic/drive_case.jl
