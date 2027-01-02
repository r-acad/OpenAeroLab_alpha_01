#!/bin/bash
# switches.sh [condition ...]: C97 with the seven reviewed second-order switches on, from the stored flow at the same condition and angle (PLAN.md, second part). Finished runs are skipped. 3 threads.
H=$(cd "$(dirname "$0")" && pwd); V=$(cd "$H/.." && pwd); L=$H/out; mkdir -p $L; cd $V/cav_newton_20261122 || exit 1; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1
J="nice -n 10 julia --startup-file=no --threads=3 --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src"
SW="tconv=1 tdiff=1 cutfix=1 bface=1 wallp=1 wallv=1 wallt=1"; FIN="steps=300 cfl=1e3 growth=1.5 cflmax=1e8 cflramp=1e4 tol=2e-9"
echo "$(date '+%F %T') Madrid switches.sh $* MSYS $$ Windows $(cat /proc/$$/winpid)" >> $H/pids.txt
for k in ${*:-1 2 3 4 5 6}; do
  case $k in 1) R=8.179e6; A="0.214 0.464 0.714";; 2) R=9.567e6; A="-0.724 -0.474 -0.224";; 3) R=1.027e7; A="-0.672 -0.422 -0.172";; 4) R=8.891e6; A="-0.367 -0.117 0.133";; 5) R=1.027e7; A="-0.780 -0.530 -0.280";; 6) R=1.0426e7; A="-0.672 -0.422 -0.172";; *) exit 1;; esac
  set -- $A; MK="mesh=marched foil=$(cygpath -m $V/ac75_angle_20261226/sections/s6c/p$k.dat) far=30 wake_aspect=100 nfoil=256 nwake=96 nnormal=128 dn1=2e-6 te_ds=5e-4"
  M="$MK sigma=12 re=$R tupdate=log tlim=3 wet=1 vortex=0.3 order=2 turb=sa wdiag=1 usemesh=1 lsolve=reusemf mach=0.05 $SW"
  for q in "0 $2" "p $3" "m $1"; do set -- $q; t=r2w${k}_$1; grep -q "^DONE" $L/$t.out 2>/dev/null && continue
    $J run_case.jl $t $M alpha=$2 start=r2k${k}_$1 $FIN > $L/$t.out 2>&1 & p=$!; sleep 1; echo "$(date '+%F %T') Madrid $t (switches.sh) julia MSYS $p Windows $(cat /proc/$p/winpid 2>/dev/null) threads 3" >> $H/pids.txt; wait $p
    echo "$(date '+%F %T') $t exit $? $(grep '^DONE\|^ERROR' $L/$t.out | tail -n 1 | cut -c1-170)" >> $H/run.log; done; done
echo "$(date '+%F %T') end switches.sh" >> $H/run.log
