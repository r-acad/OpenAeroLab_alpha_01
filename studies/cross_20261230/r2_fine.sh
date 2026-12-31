#!/bin/bash
# r2_fine.sh : condition 3 of option C on the finer mesh (rule X3 in R2.md); design angle first, then the two others side by side. 6 threads, then 2 x 4.
V=$(cd "$(dirname "$0")/.." && pwd); L=$V/cross_20261230; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
J="julia --startup-file=no --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src"; CAP="steps=60 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; FIN="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
go(){ local n=$1 out=$2; shift 2; $J --threads=$n "$@" > $L/$out.out 2>&1 & echo "$(date '+%F %T') Madrid $out (r2_fine.sh) julia MSYS $! Windows $(cat /proc/$!/winpid) threads $n" >> $L/pids.txt; wait $!; echo "$(date '+%F %T') $out exit $? $(grep '^DONE\|^ERROR' $L/$out.out | tail -n 1 | cut -c1-160)" >> $L/r2.log; }
echo "$(date '+%F %T') Madrid r2_fine.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> $L/pids.txt; t=r2f3; a0=-0.274817
MK="mesh=marched foil=$(cygpath -m $V/ac75_angle_20261226/sections/c25bf/p3.dat) far=30 wake_aspect=100 nfoil=384 nwake=144 nnormal=192 dn1=1.333e-6 te_ds=3.333e-4"
M="$MK sigma=12 re=1.027e7 tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 lsolve=reusemf mach=0.05"
go 6 ${t}_c interp_state.jl r2c3_0 ${t}_c $MK alpha=$a0
go 6 ${t}_a run_case.jl ${t}_a $M alpha=$a0 start=${t}_c $CAP
go 6 ${t}_0 run_case.jl ${t}_0 $M alpha=$a0 start=${t}_a $FIN
grep -q "${t}_0 exit 0 DONE" $L/r2.log || { echo "$t: no flow at the design angle"; tail -n 5 $L/${t}_*.out | cut -c1-200; exit 1; }
go 4 ${t}_m run_case.jl ${t}_m $M alpha=-0.524817 anglechange=1 start=${t}_0 $FIN & a=$!; go 4 ${t}_p run_case.jl ${t}_p $M alpha=-0.024817 anglechange=1 start=${t}_0 $FIN & b=$!; wait $a $b
tail -n 5 $L/r2.log
