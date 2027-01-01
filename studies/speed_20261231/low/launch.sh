#!/bin/bash
# launch.sh <name> <script> <arguments>...: one GPU job with the public solver's project, its Windows PID recorded
cd "$(dirname "$0")"; R=$(cygpath -m "$PWD/../../../../01_PUBLIC_PROJECT_REPOSITORY"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=${THREADS:-6} AIRFOIL_GPU_LOCK_MAX_WAIT=14400; n=$1; s=$2; shift 2; mkdir -p ../../../TEMP_DELETEABLE/speed/priv
julia --startup-file=no --project=$R/solvers/pbcav_s1030/src/pbcav $s $R "$(cygpath -m "$PWD/../../../TEMP_DELETEABLE/speed/priv")" "$@" > results/$n.txt 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid $s $n julia MSYS $P Windows $(cat /proc/$P/winpid) threads $JULIA_NUM_THREADS" >> ../pids.txt; wait $P; echo "$n exit $?"
