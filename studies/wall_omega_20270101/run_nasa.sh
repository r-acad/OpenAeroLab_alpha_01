#!/bin/bash
# run_nasa.sh <0|10> : NASA's NACA 0012 in the hydrofoil solver (448 x 128 cells), the mesh made twice as fine in one direction only: t along the wall and the wake, n away from the wall (first cell halved);
# each with the corrected wall (wallw=1) and with today's (0). The settled flow is carried over (interp_state.jl) and marched on. Frozen copy TEMP_DELETEABLE/wh1 (2e7ffa2 with the faster carry-over tool), processor, 4 threads.
H="<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT"; W=$H/validation/wall_omega_20270101; cd "$H/TEMP_DELETEABLE/wh1" || exit 1
export CUDA_VISIBLE_DEVICES=-1 HYDROFOIL_RESULTS="$W/hyd" OPENBLAS_NUM_THREADS=4; J="nice -n 5 julia --startup-file=no --threads=4 --project=src"; D=solvers/hydrofoil
echo "$(date '+%F %T') Madrid run_nasa.sh $1 bash $$ Windows $(cat /proc/$$/winpid)" >> $W/pids.txt
go() { g=$1; shift; "$@" > $W/results/$g.out 2>&1 < /dev/null & p=$!; sleep 1; echo "$(date '+%F %T') Madrid $g julia $p Windows $(cat /proc/$p/winpid) threads 4" >> $W/pids.txt; wait $p; }
S="foil=$D/data/naca0012_tmr_sharp.dat"; A="alpha=$1"; [ "$1" = 10 ] && A="alpha=10 vortex=0.3"
N="usemesh=1 $S re=6e6 mach=0.15 sigma=12 tupdate=log tlim=3 wet=1 order=2 nutinf=2 sst_guard=2 $A"; F="steps=80 cfl=50 growth=2 cflmax=1e9 cflramp=1e4 tol=1e-9 kwlag=2 kwexact=1e-3"
for d in n t; do
    [ $d = n ] && K="nfoil=256 nwake=96 nnormal=256 dn1=1e-6" || K="nfoil=512 nwake=192 nnormal=128 dn1=2e-6 te_ds=2.5e-4"
    for w in 1 0; do
        t=nasa$1_$d$w; s=nasa$1_${d}_start; [ $w = 1 ] && go $s $J $D/interp_state.jl w12_$1 $s mesh=marched $S $K far=30 wake_aspect=100 alpha=$1
        go $t $J $D/run_case.jl $t $N start=$s $F wallw=$w
        echo "$t $(date +%T) steps $(grep -c 'res/ref' $W/results/$t.out) $(grep '^DONE\|ERROR' $W/results/$t.out | head -2)"
    done
done
echo "ended $(date +%T)"
