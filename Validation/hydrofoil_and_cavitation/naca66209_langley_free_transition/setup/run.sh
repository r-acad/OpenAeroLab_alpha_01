#!/bin/bash
# run.sh : NACA 66-209 in air, smooth, Re 3 million, with the hydrofoil solver. Run it from the repository's folder; about six and a half hours with 4 threads. Results: solvers/hydrofoil/results, or the folder in HYDROFOIL_RESULTS.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'; export OPENBLAS_NUM_THREADS=1
M="mesh=marched foil=$(dirname "$0")/naca66209.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100 re=3e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1"
C='steps=250 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6'; F='steps=80 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9'; SA='vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1'
# turbulent from the nose, angle by angle
$J $S/run_case.jl n209_o1 $M alpha=0 nutinf=2 sst_guard=2 kwlag=2 kwexact=5e-4 order=1 steps=250 cfl=5 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6
$J $S/run_case.jl n209_ta $M alpha=0 $SA sa_init=1 start=n209_o1 $C
$J $S/run_case.jl n209_t $M alpha=0 $SA start=n209_ta $F
prev=n209_t; for a in 2 4 5; do $J $S/run_case.jl n209_t${a}a $M alpha=$a anglechange=1 $SA start=$prev $C; $J $S/run_case.jl n209_t$a $M alpha=$a $SA start=n209_t${a}a $F; prev=n209_t$a; done
# transition held, then predicted: each pass reads the place from the pressure of the last flow and moves half way there
$J $S/run_case.jl n209_4a $M alpha=4 $SA trip_upper=0.05 trip_lower=0.5 trip_ramp=0.06 start=n209_t4 $C
$J $S/run_case.jl n209_4 $M alpha=4 $SA trans=en trip_ramp=0.06 en_passes=14 start=n209_4a $F
$J $S/run_case.jl n209_5a $M alpha=5 anglechange=1 $SA trans=en trip_ramp=0.06 en_passes=0 start=n209_4 $C
$J $S/run_case.jl n209_5 $M alpha=5 $SA trans=en trip_ramp=0.06 en_passes=14 start=n209_5a $F
# the same with the solver's own length for the growth of turbulence, 0.02 chord (the fourth flow does not come to rest)
$J $S/run_case.jl n209r_4a $M alpha=4 $SA trip_upper=0.0056 trip_lower=0.762 trip_ramp=0.02 start=n209_4 $C
$J $S/run_case.jl n209r_4 $M alpha=4 $SA trans=en trip_ramp=0.02 en_passes=14 start=n209r_4a $F
$J $S/run_case.jl n209r_5a $M alpha=5 anglechange=1 $SA trans=en trip_ramp=0.02 en_passes=0 start=n209r_4 $C
$J $S/run_case.jl n209r_5 $M alpha=5 $SA trans=en trip_ramp=0.02 en_passes=14 start=n209r_5a $F
