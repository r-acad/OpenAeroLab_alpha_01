#!/bin/bash
# NACA 66(mod)-312 at 6 degrees in the 1.28-chord tunnel: the flow without vapour with the public solver, from nothing. Start it in the repository's folder (the first time install the packages as solvers/hydrofoil/README.md says).
# A rough start in open water at 0 degrees. Then for each angle: turned and carried into the tunnel, first order, second order, and the finish. The last line of run<angle> gives lift and drag;
# flow, loads and history go to solvers/hydrofoil/results/<name of the run>. kwlag=2 holds the turbulence back in each step's matrix until what is left of the equations is below kwexact. Without it the flow at the nose did not settle. It does not change the answer.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'
W="foil=Validation/hydrofoil_and_cavitation/naca66mod312_wetted/setup/naca66mod312.dat re=0.8e6 sigma=8 wet=1 tupdate=log tlim=3 kwlag=2"; C='growth=1.5 cflmax=1e3 cflramp=1e4'
$J $S/run_case.jl run_open $W sst_guard=2 alpha=0 mesh=marched nfoil=192 nwake=64 nnormal=96 dn1=2e-6 far=30 wake_aspect=100 nutinf=2 order=1 kwexact=5e-4 steps=100 cfl=5 $C tol=1e-3
for a in 6; do
  K="$W alpha=$a mesh=tunnel height=1.28 xin=-1.3333 xout=5 nfoil=224 nwake=80 nnormal=64 upper=0.6 le_ds=6e-4 te_ds=4e-3 dn1=8e-5 quality=sharp qrelax=0,300,1.15,0.05,3 gates=0 wake_aspect=100"
  $J $S/interp_state.jl run_open run${a}_start $K sst_guard=2 turn=1
  $J $S/run_case.jl run${a}_first $K sst_guard=2 start=run${a}_start order=1 kwexact=5e-4 steps=250 cfl=5 $C tol=1e-6
  $J $S/run_case.jl run${a}_second $K sst_guard=2 start=run${a}_first order=2 kwexact=1e-2 steps=250 cfl=20 $C tol=1e-6
  $J $S/run_case.jl run${a} $K sst_guard=2 start=run${a}_second order=2 kwexact=1e-2 steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9
done
