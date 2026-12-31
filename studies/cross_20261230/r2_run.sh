#!/bin/bash
# r2_run.sh : hydrofoil option C (c25bf) at conditions 3 and 5 in the hydrofoil solver; rules in R2.md. Two streams, 4 threads each, processor only.
V=$(cd "$(dirname "$0")/.." && pwd); L=$V/cross_20261230; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
J="julia --startup-file=no --threads=4 --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src"
CAP="steps=60 cfl=20 growth=1.5 cflmax=1e3 cflramp=1e4 tol=1e-6"; FIN="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
go(){ local out=$1; shift; $J "$@" > $L/$out.out 2>&1 & echo "$(date '+%F %T') Madrid $out julia MSYS $! Windows $(cat /proc/$!/winpid) threads 4" >> $L/pids.txt; wait $!; echo "$(date '+%F %T') $out exit $? $(grep '^DONE\|^ERROR' $L/$out.out | tail -n 1 | cut -c1-160)" >> $L/r2.log; }
point(){ # point <condition> <start state> <angle -> <angle 0> <angle +>
  local k=$1 s=$2 am=$3 a0=$4 ap=$5 t=r2c$1; local MK="mesh=marched foil=$(cygpath -m $V/ac75_angle_20261226/sections/c25bf/p$k.dat) far=30 wake_aspect=100 nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4"
  local M="$MK sigma=12 re=1.027e7 tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 lsolve=reusemf"
  go ${t}_c interp_state.jl $s ${t}_c $MK alpha=$a0
  go ${t}_a run_case.jl ${t}_a $M mach=0.15 alpha=$a0 start=${t}_c $CAP
  go ${t}_s run_case.jl ${t}_s $M mach=0.15 alpha=$a0 start=${t}_a $FIN
  go ${t}_0 run_case.jl ${t}_0 $M mach=0.05 alpha=$a0 start=${t}_s remap=1 $FIN
  go ${t}_m run_case.jl ${t}_m $M mach=0.05 alpha=$am start=${t}_0 $FIN
  go ${t}_p run_case.jl ${t}_p $M mach=0.05 alpha=$ap start=${t}_0 $FIN
}
echo "$(date '+%F %T') start, script MSYS $$ Windows $(cat /proc/$$/winpid)" >> $L/r2.log
point 3 a75v3 -0.524817 -0.274817 -0.024817 & a=$!; point 5 a75v5 -0.564086 -0.314086 -0.064086 & b=$!; wait $a $b; echo "$(date '+%F %T') end" >> $L/r2.log; cat $L/r2.log
