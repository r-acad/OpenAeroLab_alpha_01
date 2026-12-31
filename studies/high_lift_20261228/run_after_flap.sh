#!/bin/bash
# run_after_flap.sh : waits for the slotted flap's polar (run_me.sh) to end, then the NACA 0012 test of both meshes on the card, then the remaining control-power sweeps
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; W=$(cygpath -m "$PWD"); R=$(cygpath -m "$T/me1")
echo "$(date '+%F %T') Madrid run_after_flap.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^ended: run_me" results/hybrid/done.txt 2>/dev/null; do sleep 20; done
while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
OPENBLAS_NUM_THREADS=1 BACKEND=cuda KIND=c,mixed WALL=300 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/t3.jl $R "$(cygpath -m "$T/lam_s")" $W/inputs/std.toml $W/sections/n0012_401.dat 4 > results/hybrid/t3_a4.log 2>&1 < /dev/null & P=$!; sleep 1
echo "$(date '+%F %T') Madrid t3.jl n0012_401 4 deg C and mixed mesh on the card (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "t3_a4 exit $? $(date '+%F %T')" >> results/hybrid/done.txt; sleep 60
exec bash run_cp2.sh d30_griffin_h1:h1 d20_plain_h1:h1 d0_plain_h1:h1s d30_plain_h1:h1 d20_griffin_h2:h2
