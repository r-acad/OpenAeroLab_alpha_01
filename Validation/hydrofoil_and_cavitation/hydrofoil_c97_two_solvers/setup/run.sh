#!/bin/bash
# Our hydrofoil section C97 at its six conditions, without vapour, with the public hydrofoil solver, from the repository's folder.
# For each condition: a first flow from nothing (SST, then SA), then three angles 0.25 degrees apart about the one that gives the required lift. About 1.5 hours a condition on three processor cores.
# The stored results were computed by going on from flows we had already. From nothing the first step needs Mach 0.15; the second goes to 0.05 and keeps the pressure (remap=1). At Mach 0.05 the first step stalls.
# Run this way at condition 1 on 1 January 2027: it settles, lift 0.07 % and drag 0.06 % from the stored run. The other conditions have not been run from nothing.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=3 --project=src'; D=Validation/hydrofoil_and_cavitation/hydrofoil_c97_two_solvers/setup
angle=(0 0.464 -0.474 -0.422 -0.117 -0.530 -0.422); re=(0 8.179e6 9.567e6 1.027e7 8.891e6 1.027e7 1.0426e7)
CAP="cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; FIN="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
for k in 1 2 3 4 5 6; do a=${angle[$k]}
  W="mesh=marched foil=$D/condition_$k.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4 far=30 wake_aspect=100 re=${re[$k]} sigma=12 wet=1 vortex=0.3 tupdate=log tlim=3"
  $J $S/run_case.jl c97_${k}_1 $W mach=0.15 alpha=$a nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
  $J $S/run_case.jl c97_${k}_2 $W mach=0.05 remap=1 alpha=$a nutinf=2 sst_guard=2 kwlag=2 kwexact=1e-2 order=2 usemesh=1 start=c97_${k}_1 steps=250 $CAP
  $J $S/run_case.jl c97_${k}_3 $W mach=0.05 alpha=$a turb=sa wdiag=1 sa_init=1 order=2 usemesh=1 start=c97_${k}_2 steps=250 $CAP
  W="$W mach=0.05 turb=sa wdiag=1 order=2 usemesh=1"
  $J $S/run_case.jl c97_${k}_0 $W alpha=$a start=c97_${k}_3 $FIN
  for d in -0.25 0.25; do b=$(awk -v a=$a -v d=$d 'BEGIN { print a + d }'); $J $S/run_case.jl c97_${k}_$d $W alpha=$b start=c97_${k}_0 anglechange=1 $FIN; done
done
