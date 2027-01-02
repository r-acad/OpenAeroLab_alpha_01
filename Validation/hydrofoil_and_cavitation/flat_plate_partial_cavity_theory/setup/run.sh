#!/bin/bash
# NACA 0004 at 3 degrees in open water with a vapour sheet at the nose, with the public hydrofoil solver, from the repository's folder.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'; D=Validation/hydrofoil_and_cavitation/flat_plate_partial_cavity_theory/setup
M="mesh=marched foil=$D/naca0004.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100 alpha=3 re=6e6 sigma=8 tupdate=log tlim=3 wet=1"
# without vapour: first order with SST, then Spalart-Allmaras
$J $S/run_case.jl fp_o1 $M nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
$J $S/run_case.jl fp_a $M turb=sa wdiag=1 sa_init=1 vortex=0.3 order=2 start=fp_o1 usemesh=1 steps=120 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
$J $S/run_case.jl fp_8 $M turb=sa wdiag=1 vortex=0.3 order=2 start=fp_a usemesh=1 steps=60 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9
# with vapour, each step from the last
C="usemesh=1 alpha=3 re=6e6 order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 trust=mix sst_guard=2 tupdate=log tlim=3 wdiag=1 abound=1 turb=sa vortex=0.3 saomega=1 pupdate=1 pkeep=0.5 floorstop=20 cprod=3000 rfloor=0.004"
prev=fp_8
for s in 1.33 1.08 0.94 0.84 0.77 0.67; do
  $J $S/run_case.jl fp_${s}_a $C sigma=$s start=$prev steps=600 cfl=20 growth=1.3 cflmax=1e3 cflramp=1e4 tol=1e-5
  $J $S/run_case.jl fp_$s $C sigma=$s start=fp_${s}_a steps=40 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=1e-8
  $J $S/cavity_report.jl fp_$s; prev=fp_$s
done
