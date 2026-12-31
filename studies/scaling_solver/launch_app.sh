#!/bin/bash
# launch_app.sh <name> <job>...: jobs through the app's own route in a new folder, the Windows PID recorded
cd "$(dirname "$0")"; PR=$(cygpath -m "$PWD/../.."); R=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; n=$1; shift
julia --startup-file=no --project=$R/third_party/JXfoil ../steady_solver/app_job.jl $R $PR/TEMP_DELETEABLE/scaling_$n "$@" > results/app_$n.txt 2>&1 &
P=$!; sleep 1; echo "$(date '+%F %T') Madrid app_job scaling $n julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2 + workers 8 OPENBLAS 1" >> pids.txt; wait $P; echo "$n exit $?"
