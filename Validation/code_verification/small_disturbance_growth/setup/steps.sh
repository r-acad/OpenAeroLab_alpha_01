#!/usr/bin/env bash
# The whole calculation, from the repository's folder: bash Validation/code_verification/small_disturbance_growth/setup/steps.sh <new folder for the results>
# One: the steady flow at 16 degrees (about 35 minutes on four threads). Two: its slowest small disturbances (6 minutes). Three: the flow plus 0.002 % of the slowest one, marched in time (12 minutes, 12 GB of memory).
set -e; HERE=$(cd "$(dirname "$0")" && pwd); S=solvers/pbcav_s1030; mkdir -p "$1"; O=$(cd "$1" && pwd); command -v cygpath > /dev/null && O=$(cygpath -m "$O")
cp "$HERE/gaw1.dat" "$O/"; export OPENBLAS_NUM_THREADS=1 PB_BACKEND=cpu PB_FOIL="$O/gaw1.dat" PB_OUT_DIR="$O" PB_WALL_CAP=7200
export PB_STOP=run PB_MESH=192,128,3e-5,1.10,80,72 PB_MESH_LE_DS=nose:0.08 PB_MESH_TE_BASE=61 PB_MESH_TE_DS=5.869577994262e-05 PB_MESH_TE_TOPOLOGY=strip PB_MESH_LEVEL=0 PB_MESH_REFINE=curve PB_ALPHA=16 PB_TURBULENCE=sst PB_SST_TU_INF=0.01 PB_SST_MUT_RATIO=10.0 PB_SST_SEPARATION=griffin2026 PB_TURB_STEP_RELAX=0.5 PB_TURB_MUT_BASE=committed PB_TURB_OMEGA_BOUND=0.2 PB_DOMAIN=freeair PB_RE=2.2e6 PB_DT=0.25 PB_MAX_STEPS=2000 PB_STEADY_TOL=1.0e-6 PB_N_OUTER_MAX=40 PB_CPL_AU=mesh PB_CPL_RESTART=60 PB_CPL_MAXIT=300 PB_CPL_VISC_NONORTH=jacobian PB_VORTEX=point PB_VORTEX_RELAX=0.5 PB_VORTEX_EVERY=10 PB_MARCH=steady PB_START=kutta PB_TURB_STEADY_TOL=1.0e-7 PB_MESH_REMAP=common PB_MESH_REMAP_KEEP=2,24 PB_MESH_REMAP_LAW=128,1.10,5 PB_MESH_REMAP_WAKE=300,500 PB_MESH_REMAP_STRIP=graded
J="julia --startup-file=no --threads=4 --project=$S/src/pbcav"
$J $S/tools/pbcav_driver.jl > "$O/solver.log" 2>&1
$J solvers/low_speed_stability/modes.jl $S "$O" "$O/modes.jls" angles=16 st=0,0.2 | tee "$O/modes.txt"
$J "$HERE/march_in_time.jl" $S "$O" "$O/modes.jls" 16 "$O/lift.csv" eps=2e-5 dt=0.5 t=60 tol=1e-12 | tee "$O/march.txt"
read -r G ST L < <(sed -n 's/.*mode growth \([^ ]*\) Strouhal \([^;]*\); steady lift \([^;]*\);.*/\1 \2 \3/p' "$O/march.txt")
$J "$HERE/read_decay.jl" "$O/lift.csv" $G $ST $L bdf2 0.5 2 60
