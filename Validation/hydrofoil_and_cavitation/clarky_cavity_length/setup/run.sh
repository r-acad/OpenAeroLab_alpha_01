#!/bin/bash
# Clark-Y 11.7 % with vapour sheets: with the public solver, from the repository's folder.
# First the flow without vapour: in Validation/hydrofoil_and_cavitation/clarky_wetted_pressure/setup/run.sh, with the angles 4 6 8 10 12 in place of 4 6.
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
sheet cy4 4 6.5e5 run4 1.26 1.22 1.18
sheet cy6 6 5.6e5 run6 2.00 1.70 1.55 1.48 1.42
sheet cy8 8 5.1e5 run8 2.60 2.20 2.08 1.96 1.84 1.72 1.68
sheet cy10 10 4.7e5 run10 3.00 2.50 2.30 2.22 2.16 2.12
sheet cy12 12 4.7e5 run12 5.00 4.00 3.20 2.70 2.45
