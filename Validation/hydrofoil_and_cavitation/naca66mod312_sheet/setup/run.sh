#!/bin/bash
# NACA 66(mod)-312 at 6 degrees with a vapour sheet, tunnel 1.28 chords high: with the public solver, from the repository's folder.
# First the flow without vapour: Validation/hydrofoil_and_cavitation/naca66mod312_wetted/setup/run.sh, which leaves the run called run6.
# Then the cavitation number at the outlet is brought down in steps, each started from the last. The first steps, from high values down to where vapour appears, may be large.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'
sheet() { # name, angle, Reynolds number, start, cavitation numbers
  n=$1; a=$2; re=$3; prev=$4; shift 4
  C="usemesh=1 alpha=$a re=$re order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 trust=mix sst_guard=2 tupdate=log tlim=3 wdiag=1 abound=1"
  for s in "$@"; do
    $J $S/run_case.jl ${n}_${s}_a $C sigma=$s start=$prev steps=600 cfl=20 growth=1.3 cflmax=1e3 cflramp=1e4 tol=1e-5
    $J $S/run_case.jl ${n}_$s $C sigma=$s start=${n}_${s}_a steps=40 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=1e-8
    $J $S/cavity_report.jl ${n}_$s; prev=${n}_$s
  done
}
sheet lr 6 0.8e6 run6 2.80 2.40 2.00 1.75 1.68
# Below this number the steady march does not settle. So the cavitation number is moved on in time and the flow marched with it.
# One chord time is 100 steps, about 1 to 1.5 hours on four processor cores; one cycle takes 10 chord times.
$J $S/run_case.jl lr_t usemesh=1 alpha=6 re=0.8e6 start=lr_1.68 sigma=1.39 steps=2600 order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 trust=mix sst_guard=2 tupdate=log tlim=3 wdiag=1 abound=1 \
  timestep=global cfl=0.01 growth=1.5 cflmax=0.01 cflmin=1e-6 cflramp=1 tscale=4 tol=0 tscheme=bdf2 tcorr=1 tutol=5e-3 tnewton=2 floorstop=5 snap=0.2 sigstep=0.001 prate=1 rfloor=0.01 tdamp=3
