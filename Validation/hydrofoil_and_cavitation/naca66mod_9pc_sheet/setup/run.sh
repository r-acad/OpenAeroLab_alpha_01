#!/bin/bash
# NACA 66(MOD), 9 % thick, with a vapour sheet: with the public solver, from the repository's folder.
# First the flow without vapour (case naca66mod_9pc_wetted, its setup/run.sh, run "run4"); then the cavitation number is brought down in steps, each from the last.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'; prev=run4
C="usemesh=1 alpha=4 re=2.05e6 order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 trust=mix sst_guard=2 tupdate=log tlim=3 wdiag=1 abound=1"
for s in 1.60 1.40 1.25 1.13 1.05 1.011; do
  $J $S/run_case.jl sheet_${s}_a $C sigma=$s start=$prev steps=600 cfl=20 growth=1.3 cflmax=1e3 cflramp=1e4 tol=1e-5
  $J $S/run_case.jl sheet_$s $C sigma=$s start=sheet_${s}_a steps=40 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=1e-8
  prev=sheet_$s
done
$J $S/cavity_report.jl sheet_1.011
