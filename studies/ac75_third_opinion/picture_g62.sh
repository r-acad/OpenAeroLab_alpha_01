#!/bin/bash
# picture_g62.sh: points 1 and 3 of the final section (iteration 62) at the required lift, as Airfoil Lab runs them (Standard, turbulent from the nose), then the pictures
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); L=$(cygpath -m $T/lam1); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; ls $T | grep -q ac75_root || mkdir -p $T/ac75_root
run(){ julia --startup-file=no --project=$L/third_party/JXfoil ../laminar_transition/app_run.jl $L "$(cygpath -m $T/ac75_root)" "$(cygpath -m $PWD/sections/g62/p$1.dat)" g62_p$1 $2 $3 turbulent 9 "$(cygpath -m $T/ac75_pic62_p$1)" > results/app_g62_p$1.txt 2>&1 & P=$!; sleep 1; echo "$(date '+%F %T') Madrid app g62_p$1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; grep "^APP\|ERROR" results/app_g62_p$1.txt; }
run 1 1.286910 3.4997e6; run 3 -0.162332 6.0046e6
