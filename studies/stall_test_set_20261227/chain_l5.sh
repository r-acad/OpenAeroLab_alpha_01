#!/bin/bash
# chain_l5.sh: after the repeat of s805_griffin: rule L5's Fine mesh check (published correction, 63(3)-618 at 11 to 13 and NACA 4412 at 13 to 15 degrees), then the plain NACA 0012 to 22 degrees, then the 63(3)-618 with a1' = 0.29 in steps of one degree
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/mg1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 STARTS=coarse,before
until tail -1 results/sweeps/done.txt | grep -q "^ended: s805_griffin"; do sleep 10; done
for n in 618_griffin_fine naca4412_griffin_fine; do
  while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  TR_WALL=1200 julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav sweep_m.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/../stall_correction_20261227/inputs/griffin_fine.toml")" "$(cygpath -m "$PWD/requests_m/$n.toml")" > results/sweeps/$n.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid sweep_m.jl $n (mg1, Fine) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; e=$?; echo "$n exit $e $(date '+%F %T')" >> results/sweeps/done.txt; sleep 20
done
mkdir -p results/m2900_618_first; cp results/runs_m/618_m2900_* results/sweeps/618_m2900.log results/m2900_618_first/
exec bash run_m.sh 0012_plain_more 618_m2900_step1
