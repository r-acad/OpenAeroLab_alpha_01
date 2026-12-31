#!/bin/bash
# r2_s6t.sh : the candidate s6t (option C's search with 0.008 more room, thickness x 0.97) at conditions 3 and 5 in the hydrofoil solver. Mesh, liquid and settings of r2_run.sh; starts from option C's converged flows (r2c3_0, r2c5_0);
# the middle angle is where option C has its lift in this solver, moved by the difference of the two shapes in the low-speed solver (-0.012 deg), so that the three angles lie about the angle that is read.
V=$(cd "$(dirname "$0")/.." && pwd); L=$V/cross_20261230; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
J="julia --startup-file=no --threads=3 --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src"
CAP="steps=60 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; FIN="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
go(){ local out=$1; shift; $J "$@" > $L/$out.out 2>&1 & echo "$(date '+%F %T') Madrid $out (r2_s6t.sh) julia MSYS $! Windows $(cat /proc/$!/winpid) threads 3" >> $L/pids.txt; wait $!; echo "$(date '+%F %T') $out exit $? $(grep '^DONE\|^ERROR' $L/$out.out | tail -n 1 | cut -c1-160)" >> $L/r2s.log; }
point(){ local k=$1 am=$2 a0=$3 ap=$4 t=r2s$1; local MK="mesh=marched foil=$(cygpath -m $V/ac75_angle_20261226/sections/s6t/p$k.dat) far=30 wake_aspect=100 nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4"
  local M="$MK sigma=12 re=1.027e7 tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 lsolve=reusemf mach=0.05"
  go ${t}_c interp_state.jl r2c${k}_0 ${t}_c $MK alpha=$a0
  go ${t}_a run_case.jl ${t}_a $M alpha=$a0 start=${t}_c $CAP
  go ${t}_0 run_case.jl ${t}_0 $M alpha=$a0 start=${t}_a $FIN
  grep -q " ${t}_0 exit 0 DONE" $L/r2s.log || { echo "$t: no flow at the middle angle" >> $L/r2s.log; return; }
  go ${t}_m run_case.jl ${t}_m $M alpha=$am start=${t}_0 anglechange=1 $FIN & go ${t}_p run_case.jl ${t}_p $M alpha=$ap start=${t}_0 anglechange=1 $FIN; wait
}
echo "$(date '+%F %T') r2_s6t.sh MSYS $$ Windows $(cat /proc/$$/winpid)" | tee -a $L/pids.txt >> $L/r2s.log
point 3 -0.681 -0.431 -0.181 & a=$!; point 5 -0.719 -0.469 -0.219 & b=$!; wait $a $b; echo "$(date '+%F %T') end" >> $L/r2s.log; cat $L/r2s.log
