#!/bin/bash
# t9_cause.sh: why T9 is missed. The small hump with the box one cell longer at the front (i), at both ends (b), on main and on tb1; two processes at a time.
ROOT=<workspace>; PRIV=$ROOT/02_PRIVATE_PROJECT_DEVELOPMENT; V=$PRIV/validation/turbulence_box_repairs_20270102; mkdir -p $V/results/t9; cd $V/results/t9
export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; echo "$(date '+%F %T') Madrid t9_cause.sh (MSYS $$, 2 processes of 1 thread)" >> $V/pids.txt
go() { S=$1; n=$2; shift 2; nice -n 10 julia --startup-file=no --threads=1 --project=$(cygpath -m $S/solvers/pbcav_s1030/src/pbcav) $(cygpath -m $S/solvers/turbulence_box/hump.jl) $n device=cpu m=100 span=0.06 units=1 block=0.5 every=5 slim=0.02 soft=1 eddies=0 "$@" > $n.log 2>&1; echo "$n exit $?"; }
M=$ROOT/01_PUBLIC_PROJECT_REPOSITORY; N=$PRIV/TEMP_DELETEABLE/tb1
(go $M main_i x0=-0.21 x1=1.5; go $M main_b x0=-0.21 x1=1.51) & (go $N new_i x0=-0.21 x1=1.5; go $N new_b x0=-0.21 x1=1.51) & wait
