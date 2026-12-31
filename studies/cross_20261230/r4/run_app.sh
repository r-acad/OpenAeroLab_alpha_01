#!/bin/bash
# bash run_app.sh <case in high_lift_20261228/results/page_points> [drop] [threads]
R=<workspace>; T=$R/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE; C=$(cygpath -m $T/r4/solver); cd $(dirname "$0")
export OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@;$(cygpath -m $R/01_PUBLIC_PROJECT_REPOSITORY/third_party/JXfoil);@stdlib"
D=$(ls -d ../../high_lift_20261228/results/page_points/$1/lowspeed/001*)
julia --startup-file=no --threads=${3:-4} --project=$C/src/pbcav app.jl $C $(cygpath -m $(realpath $D)) ${2:-0} & echo "$(date '+%F %T') Madrid r4/app.jl $1 drop ${2:-0} julia MSYS $! Windows $(cat /proc/$!/winpid) threads ${3:-4}" >> ../pids.txt; wait $!
