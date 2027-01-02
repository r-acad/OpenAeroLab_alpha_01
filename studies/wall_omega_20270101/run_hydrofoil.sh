#!/bin/bash
# run_hydrofoil.sh : this morning's settled flows of the hydrofoil solver gone on with wallw=1 (omega at the wall without the scheme's own error), and once with the new code and wallw=0 (must not move). Processor, 4 threads, one at a time.
H="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT"; W=$H/validation/wall_omega_20270101; cd "$H/TEMP_DELETEABLE/mr1" || exit 1; mkdir -p $W/hyd
export CUDA_VISIBLE_DEVICES=-1 HYDROFOIL_RESULTS="$W/hyd" OPENBLAS_NUM_THREADS=4; J="nice -n 5 julia --startup-file=no --threads=4 --project=src"; R=solvers/hydrofoil/run_case.jl
echo "$(date '+%F %T') Madrid run_hydrofoil.sh bash $$ Windows $(cat /proc/$$/winpid)" >> $W/pids.txt
for s in q9_sst q12_0 q12_10; do [ -d $W/hyd/$s ] || cp -r $H/validation/hydrofoil_cases_20270101/results/$s $W/hyd/; done
run() { t=$1; shift; $J $R $t "$@" > $W/results/$t.out 2>&1 < /dev/null & p=$!; sleep 1; echo "$(date '+%F %T') Madrid $t julia $p Windows $(cat /proc/$p/winpid) threads 4" >> $W/pids.txt; wait $p; echo "$t $(date +%T) steps $(grep -c 'res/ref' $W/results/$t.out) $(grep '^DONE\|ERROR' $W/results/$t.out | tail -n 1 | cut -c1-220)"; }
T="usemesh=1 foil=caltech re=2.05e6 sigma=8 tupdate=log tlim=3 wet=1 alpha=4 order=2 start=q9_sst"
N="usemesh=1 foil=solvers/hydrofoil/data/naca0012_tmr_sharp.dat re=6e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1 order=2 nutinf=2 sst_guard=2"; F="steps=60 cfl=1e3 growth=2 cflmax=1e9 cflramp=1e4 tol=1e-9"
run w9_0 $T steps=2 cfl=1e5 tol=1e-10
run w9_1 $T $F wallw=1 kwlag=2 kwexact=1e-3
run w12_0 $N alpha=0 start=q12_0 $F wallw=1 kwlag=2 kwexact=1e-3
run w12_10 $N alpha=10 vortex=0.3 start=q12_10 $F wallw=1 kwlag=2 kwexact=1e-3
echo "ended $(date +%T)"
