#!/bin/bash
# r3_hydro.sh : NACA 66(mod)-312 at 0 and 2 deg in the hydrofoil solver with the low-speed transition rule (rules H1 to H3 in R3.md); keys of chain_lam66.sh. Two streams, 3 threads each.
V=$(cd "$(dirname "$0")/.." && pwd); L=$V/cross_20261230; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
M="mesh=marched foil=../../tools/naca66mod312_a08.dat nfoil=256 nwake=96 nnormal=128 dn1=2e-6 far=30 wake_aspect=100 re=3e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 trans=en trip_ramp=0.06 steps=80 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
go(){ local t=$1 a=$2 s=$3; julia --startup-file=no --threads=3 --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src run_case_low.jl $t $M alpha=$a start=$s > $L/$t.out 2>&1 & echo "$(date '+%F %T') Madrid $t (r3_hydro.sh) julia MSYS $! Windows $(cat /proc/$!/winpid) threads 3" >> $L/pids.txt; wait $!; echo "$(date '+%F %T') $t exit $? $(grep '^DONE\|^ERROR' $L/$t.out | tail -n 1 | cut -c1-160)"; }
go h66E2 2 n66E2c & a=$!; go h66E0 0 n66E0 & b=$!; wait $a $b; grep -h "^e^N pass\|^DONE" $L/h66E2.out $L/h66E0.out | cut -c1-230
