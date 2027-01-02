#!/bin/bash
# t9_run.sh: rule T9 on the reviewer's own case (P/queue3.sh: whole box, x/c -1.1 to 1.9), main and tb1 side by side.
ROOT=<workspace>; PRIV=$ROOT/02_PRIVATE_PROJECT_DEVELOPMENT; V=$PRIV/validation/turbulence_box_repairs_20270102; mkdir -p $V/results/t9; cd $V/results/t9
export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; echo "$(date '+%F %T') Madrid t9_run.sh (MSYS $$, 2 processes of 1 thread)" >> $V/pids.txt
go() { nice -n 10 julia --startup-file=no --threads=1 --project=$(cygpath -m $1/solvers/pbcav_s1030/src/pbcav) $(cygpath -m $1/solvers/turbulence_box/hump.jl) $2 device=cpu m=100 units=1 block=0.5 every=5 span=0.06 slim=0.02 soft=1 eddies=0 > $2.log 2>&1; echo "$2 exit $?"; }
go $ROOT/01_PUBLIC_PROJECT_REPOSITORY whole_main & go $PRIV/TEMP_DELETEABLE/tb1 whole_new & wait
