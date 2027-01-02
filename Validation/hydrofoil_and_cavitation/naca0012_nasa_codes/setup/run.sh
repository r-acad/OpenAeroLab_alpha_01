#!/bin/bash
# NACA 0012, Re 6 million, against NASA's comparison case: with the public solver, from the repository's folder (the first time install the packages as solvers/hydrofoil/README.md says).
# 0 degrees: first order, second order with limited steps, finish. 10 degrees: the first-order flow at 0 degrees is turned, then the same; the SA run starts from the SST one.
# The last line each run prints gives lift and drag; flow, loads and history go to solvers/hydrofoil/results/<name of the run>.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'
M="mesh=marched foil=Validation/hydrofoil_and_cavitation/naca0012_nasa_codes/setup/naca0012_sharp.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100"
W="re=6e6 mach=0.15 sigma=12 wet=1 tupdate=log tlim=3"; T="nutinf=2 sst_guard=2"; FIRST="steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; SECOND="order=2 usemesh=1 steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; END="order=2 usemesh=1 steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
$J $S/run_case.jl n0_1 $M alpha=0 $W $T order=1 $FIRST
$J $S/run_case.jl n0_2 $M alpha=0 $W $T $SECOND start=n0_1
$J $S/run_case.jl n0 $M alpha=0 $W $T $END start=n0_2
V="vortex=0.3 kwlag=2"
$J $S/interp_state.jl n0_1 n10_0 $M alpha=10 turn=1
$J $S/run_case.jl n10_1 $M alpha=10 $W $T $V kwexact=1e-6 order=1 usemesh=1 $FIRST start=n10_0
$J $S/run_case.jl n10_2 $M alpha=10 $W $T $V kwexact=5e-4 $SECOND start=n10_1
$J $S/run_case.jl n10 $M alpha=10 $W $T $V kwexact=5e-4 $END start=n10_2
$J $S/run_case.jl n10sa_2 $M alpha=10 $W vortex=0.3 turb=sa wdiag=1 sa_init=1 $SECOND start=n10
$J $S/run_case.jl n10sa $M alpha=10 $W vortex=0.3 turb=sa wdiag=1 $END start=n10sa_2
