#!/bin/bash
# r2_angles.sh : the flows of r2_run.sh a quarter of a degree either side, which stopped at once because anglechange=1 was missing (the solver refuses a new angle on a stored mesh unless it is asked for).
# Same settings, that key added. Condition 5 at once, condition 3 when r2_run.sh has its flow at the design angle.
V=$(cd "$(dirname "$0")/.." && pwd); L=$V/cross_20261230; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
J="julia --startup-file=no --threads=4 --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src"; FIN="steps=150 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
go(){ local out=$1; shift; [ -f $L/$out.out ] && mv $L/$out.out $L/${out}_refused.out; $J "$@" > $L/$out.out 2>&1 & echo "$(date '+%F %T') Madrid $out (r2_angles.sh) julia MSYS $! Windows $(cat /proc/$!/winpid) threads 4" >> $L/pids.txt; wait $!; echo "$(date '+%F %T') $out exit $? $(grep '^DONE\|^ERROR' $L/$out.out | tail -n 1 | cut -c1-160)" >> $L/r2.log; }
point(){ local k=$1 am=$2 ap=$3 t=r2c$1
  until grep -q " ${t}_p exit" $L/r2.log; do sleep 20; done                       # r2_run.sh is through with this condition
  grep -q " ${t}_0 exit 0 DONE" $L/r2.log || { echo "$t: no flow at the design angle" >> $L/r2.log; return; }
  local M="mesh=marched foil=$(cygpath -m $V/ac75_angle_20261226/sections/c25bf/p$k.dat) far=30 wake_aspect=100 nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4 sigma=12 re=1.027e7 tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 lsolve=reusemf anglechange=1"
  go ${t}_m run_case.jl ${t}_m $M mach=0.05 alpha=$am start=${t}_0 $FIN
  go ${t}_p run_case.jl ${t}_p $M mach=0.05 alpha=$ap start=${t}_0 $FIN
}
echo "$(date '+%F %T') r2_angles.sh MSYS $$ Windows $(cat /proc/$$/winpid)" >> $L/pids.txt
point 3 -0.524817 -0.024817 & a=$!; point 5 -0.564086 -0.064086 & b=$!; wait $a $b; tail -n 4 $L/r2.log
