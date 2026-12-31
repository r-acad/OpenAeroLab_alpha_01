#!/bin/bash
# chain_l6.sh: Amendment 4. After the repeat of s805_griffin: the NACA 4412 at 14 degrees with one transition station from two starts; rule L5's Fine mesh check; then what the review asked for beside it
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400
one(){ # name, input, seconds an angle, starts
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  STARTS=$4 TR_WALL=$3 julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/$2.toml")" "$(cygpath -m "$PWD/requests_m/$1.toml")" > results/sweeps/$1.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $1 (mg1, $2) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$1 exit $e $(date '+%F %T')" >> results/sweeps/done.txt; sleep 20; }
until tail -1 results/sweeps/done.txt | grep -q "^ended: s805_griffin"; do sleep 10; done
one c14_below griffin 600 coarse,before
one c14_above griffin 600 plain
one naca4412_griffin_fine griffin_fine 1200 coarse,before
one 618_griffin_fine griffin_fine 1200 coarse,before
echo "fine ended $(date '+%F %T')" >> results/sweeps/done.txt
one nlf0416_griffin_top griffin 600 coarse,before
one 618_griffin_n5 griffin 300 coarse,before
one naca4412_griffin_down griffin 300 coarse,before
mkdir -p results/m2900_618_first; cp results/runs_m/618_m2900_* results/sweeps/618_m2900.log results/m2900_618_first/
exec bash run_m.sh 0012_plain_more 618_m2900_step1
