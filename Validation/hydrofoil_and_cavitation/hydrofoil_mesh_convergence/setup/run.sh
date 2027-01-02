#!/bin/bash
# One hydrofoil section on three meshes, with the public hydrofoil solver, from the repository's folder. The finest mesh takes several hours on four processor cores.
# Our runs laid the mesh on the exact curve; here the section comes as points, so the last digits may differ. The first mesh was run this way on 1 January 2027 and repeated the stored values; the two finer ones were not run in this form.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'; F=Validation/hydrofoil_and_cavitation/hydrofoil_mesh_convergence/setup/section.dat
W="mesh=marched foil=$F far=30 wake_aspect=100 alpha=2.58 re=3.5e6 mach=0.15 sigma=12 wet=1 vortex=0.3 tupdate=log tlim=3"
M0="nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4"
M1="nfoil=384 nwake=144 nnormal=192 dn1=1.33333333333e-06 te_ds=0.000333333333333 le_ds_factor=0.04 g1=1.09128093385 cap=0.00266666666667 g3=1.11666097371"
M2="nfoil=512 nwake=192 nnormal=256 dn1=1e-06 te_ds=0.00025 le_ds_factor=0.03 g1=1.0677078252 cap=0.002 g3=1.08627804912"
CAP="steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; END="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
# the flow on the first mesh: first order and second order with SST, then SA
$J $S/run_case.jl m0_1 $W $M0 nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
$J $S/run_case.jl m0_2 $W $M0 nutinf=2 sst_guard=2 kwlag=2 kwexact=1e-2 order=2 usemesh=1 start=m0_1 $CAP
$J $S/run_case.jl m0_3 $W $M0 turb=sa wdiag=1 sa_init=1 order=2 usemesh=1 start=m0_2 $CAP
$J $S/run_case.jl m0 $W $M0 turb=sa wdiag=1 order=2 usemesh=1 start=m0_3 $END
# carried to the finer meshes
for n in 1 2; do
  [ $n = 1 ] && M=$M1 || M=$M2
  $J $S/interp_state.jl m$((n-1)) m${n}_0 $W $M
  $J $S/run_case.jl m${n}_1 $W $M turb=sa wdiag=1 order=2 usemesh=1 start=m${n}_0 $CAP
  $J $S/run_case.jl m$n $W $M turb=sa wdiag=1 order=2 usemesh=1 start=m${n}_1 $END
done
