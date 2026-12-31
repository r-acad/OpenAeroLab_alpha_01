#!/bin/bash
# picture_options_p3.sh: as picture_c50_p3.sh, for the two options at the present thickness: l50b (0.9 of the lift, 0.5 degrees more angle) and c25b (full lift, 0.25 degrees more angle), point 3
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); L=$(cygpath -m $T/lam1); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; mkdir -p $T/ac75_root pictures
run(){ julia --startup-file=no --project=$L/third_party/JXfoil ../laminar_transition/app_run.jl $L "$(cygpath -m $T/ac75_root)" "$(cygpath -m $PWD/$2)" $1 $3 $4 turbulent 9 "$(cygpath -m $T/ac75_pic_$1)" > results/app_$1.txt 2>&1 & P=$!; sleep 1; echo "$(date '+%F %T') Madrid app $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; grep "^APP\|ERROR" results/app_$1.txt | cut -c1-300; }
draw(){ julia --startup-file=no --project=$L/third_party/JXfoil ../ac75_third_opinion/picture.jl $L pictures/$1.png "$2" "$(cygpath -m $T/ac75_pic_$1)" 0.33 "$3" 2>&1 | tail -2; }
run l50b_p3_up sections/l50b/p3.dat -0.007 6.0e6; run c25b_p3_up sections/c25b/p3.dat -0.017 6.0e6
draw l50b_p3_up "Present thickness, 10 % less lift: 0.5° more angle than the lift needs" "Fast point (Reynolds number 6 million, required lift 0.17 instead of 0.19), turbulent flow. 10.0 % thick."; draw c25b_p3_up "Present thickness, full lift: 0.25° more angle than the lift needs" "Fast point (Reynolds number 6 million, required lift 0.19), turbulent flow. 10.0 % thick."
echo done
