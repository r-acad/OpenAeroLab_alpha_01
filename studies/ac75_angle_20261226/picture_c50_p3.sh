#!/bin/bash
# picture_c50_p3.sh: as picture_c50.sh, for point 3 (required lift 0.19, limit 0.33), the point with the smallest margin
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); L=$(cygpath -m $T/lam1); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; mkdir -p $T/ac75_root pictures
run(){ julia --startup-file=no --project=$L/third_party/JXfoil ../laminar_transition/app_run.jl $L "$(cygpath -m $T/ac75_root)" "$(cygpath -m $PWD/$2)" $1 $3 $4 turbulent 9 "$(cygpath -m $T/ac75_pic_$1)" > results/app_$1.txt 2>&1 & P=$!; sleep 1; echo "$(date '+%F %T') Madrid app $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; grep "^APP\|ERROR" results/app_$1.txt | cut -c1-300; }
draw(){ julia --startup-file=no --project=$L/third_party/JXfoil ../ac75_third_opinion/picture.jl $L pictures/$1.png "$2" "$(cygpath -m $T/ac75_pic_$1)" 0.33 "$3" 2>&1 | tail -2; }
run g62_p3_up ../ac75_third_opinion/sections/g62/p3.dat 0.339 6.0e6; run c50_p3_up sections/c50/p3.dat -0.224 6.0e6
draw g62_p3_up "Present hydrofoil section, 0.5° more angle than the lift needs" "Fast point (Reynolds number 6 million, required lift 0.19), turbulent flow."; draw c50_p3_up "Hydrofoil section for ±0.5°, 0.5° more angle than the lift needs" "Fast point (Reynolds number 6 million, required lift 0.19), turbulent flow. 8.9 % thick instead of 10.0 %."
echo done
