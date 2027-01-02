#!/bin/bash
# The hydrofoil section at its six conditions, without vapour, with the public hydrofoil solver, from the repository's folder.
# angle = angle of the nose-to-tail line of the outline in setup/condition_<k>.dat against the stream, close to the required lift; adjust it from the printed lift (slope about 0.108 per degree).
# The tables give the angle of the section with its flap at zero. Setting the flap turns the nose-to-tail line; angle here = angle in the table + 0.4547, -0.5811, -0.6251, -0.1448, -0.7531, -1.0045 degrees for conditions 1 to 6. About an hour for one condition on four processor cores.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'; D=Validation/hydrofoil_and_cavitation/hydrofoil_three_solvers/setup
angle=(0 1.4914 0.5089 -0.1084 1.0045 -0.0327 -0.1879); re=(0 3.5e6 5e6 6e6 4e6 6e6 8e6)
for k in 1 2 3 4 5 6; do
  W="mesh=marched foil=$D/condition_$k.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100 re=${re[$k]} mach=0.15 sigma=12 wet=1 vortex=0.3 tupdate=log tlim=3"
  $J $S/run_case.jl c${k}_1 $W alpha=${angle[$k]} nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
  $J $S/run_case.jl c${k}_2 $W alpha=${angle[$k]} nutinf=2 sst_guard=2 kwlag=2 kwexact=1e-2 order=2 usemesh=1 start=c${k}_1 steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
  $J $S/run_case.jl c${k}_3 $W alpha=${angle[$k]} turb=sa wdiag=1 sa_init=1 order=2 usemesh=1 start=c${k}_2 steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
  $J $S/run_case.jl c$k $W alpha=${angle[$k]} turb=sa wdiag=1 order=2 usemesh=1 start=c${k}_3 steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9
done
