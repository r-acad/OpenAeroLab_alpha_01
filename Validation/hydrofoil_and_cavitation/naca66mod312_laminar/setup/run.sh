#!/bin/bash
# NACA 66(mod)-312 with transition found by the e^N rule, with the public hydrofoil solver, from the repository's folder.
# Each pass of the loop marches the flow, reads where the rule puts transition, and moves it half way there, until it stays within 0.001 chord.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'
M="mesh=marched foil=$S/data/naca66mod312_a08.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100 re=3e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1"
C='steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6'; F='steps=80 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9'; SA='vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1'
# turbulent from the nose: first order with SST, then Spalart-Allmaras
$J $S/run_case.jl tr_o1 $M alpha=0 nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
$J $S/run_case.jl tr_ta $M alpha=0 $SA sa_init=1 start=tr_o1 $C
$J $S/run_case.jl tr_t $M alpha=0 $SA start=tr_ta $F
# transition held at half the chord, then the loop, angle by angle
$J $S/run_case.jl tr_0a $M alpha=0 $SA trip_upper=0.5 trip_lower=0.5 trip_ramp=0.06 start=tr_t $C
$J $S/run_case.jl tr_0 $M alpha=0 $SA trans=en trip_ramp=0.06 en_tmax=0.92 start=tr_0a $F
prev=tr_0
for a in 2 4; do
  $J $S/run_case.jl tr_${a}a $M alpha=$a anglechange=1 $SA trans=en trip_ramp=0.06 en_tmax=0.92 en_passes=0 start=$prev $C
  $J $S/run_case.jl tr_$a $M alpha=$a $SA trans=en trip_ramp=0.06 en_tmax=0.92 en_passes=14 start=tr_${a}a $F
  prev=tr_$a
done
