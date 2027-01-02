#!/bin/bash
# run_keys.sh : NASA's 10-degree case gone on from the corrected wall (w12_10) with the solver's accuracy keys of December: first all together, then the turbulence convection alone
H="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT"; W=$H/validation/wall_omega_20270101; cd "$H/TEMP_DELETEABLE/mr1" || exit 1
export CUDA_VISIBLE_DEVICES=-1 HYDROFOIL_RESULTS="$W/hyd" OPENBLAS_NUM_THREADS=4; J="nice -n 5 julia --startup-file=no --threads=4 --project=src"; R=solvers/hydrofoil/run_case.jl
echo "$(date '+%F %T') Madrid run_keys.sh bash $$ Windows $(cat /proc/$$/winpid)" >> $W/pids.txt
run() { t=$1; shift; $J $R $t "$@" > $W/results/$t.out 2>&1 < /dev/null & p=$!; sleep 1; echo "$(date '+%F %T') Madrid $t julia $p Windows $(cat /proc/$p/winpid) threads 4" >> $W/pids.txt; wait $p; echo "$t $(date +%T) steps $(grep -c 'res/ref' $W/results/$t.out) $(grep '^DONE\|ERROR' $W/results/$t.out | tail -n 1 | cut -c1-220)"; }
N="usemesh=1 foil=solvers/hydrofoil/data/naca0012_tmr_sharp.dat re=6e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1 order=2 nutinf=2 sst_guard=2"
F="steps=60 cfl=1e3 growth=2 cflmax=1e9 cflramp=1e4 tol=1e-9 wallw=1 kwlag=2 kwexact=1e-3 alpha=10 vortex=0.3"
run w12_10k $N start=w12_10 $F tconv=1 tdiff=1 cutfix=1 bface=1 wallp=1 wallv=1 wallt=1
run w12_10t $N start=w12_10 $F tconv=1
echo "ended $(date +%T)"
