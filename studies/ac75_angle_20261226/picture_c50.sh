#!/bin/bash
# picture_c50.sh: point 1 at half a degree more than the required lift needs, the present section (iteration 62) and c50, as Airfoil Lab runs them (Standard, turbulent from the nose); then the pictures
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); L=$(cygpath -m $T/lam1); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; mkdir -p $T/ac75_root pictures
run(){ julia --startup-file=no --project=$L/third_party/JXfoil ../laminar_transition/app_run.jl $L "$(cygpath -m $T/ac75_root)" "$(cygpath -m $PWD/$2)" $1 $3 $4 turbulent 9 "$(cygpath -m $T/ac75_pic_$1)" > results/app_$1.txt 2>&1 & P=$!; sleep 1; echo "$(date '+%F %T') Madrid app $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; grep "^APP\|ERROR" results/app_$1.txt | cut -c1-300; }
run g62_p1_up ../ac75_third_opinion/sections/g62/p1.dat 1.786910 3.4997e6; run c50_p1_up sections/c50/p1.dat 0.794 3.4997e6
draw(){ julia --startup-file=no --project=$L/third_party/JXfoil ../ac75_third_opinion/picture.jl $L pictures/$1.png "$2" "$(cygpath -m $T/ac75_pic_$1)" 0.52 "$3" 2>&1 | tail -2; }
draw g62_p1_up "Present hydrofoil section, 0.5° more angle than the lift needs" "Slowest point (Reynolds number 3.5 million, required lift 0.50), turbulent flow."; draw c50_p1_up "Hydrofoil section for ±0.5°, 0.5° more angle than the lift needs" "Slowest point (Reynolds number 3.5 million, required lift 0.50), turbulent flow. 8.9 % thick instead of 10.0 %."
echo done
