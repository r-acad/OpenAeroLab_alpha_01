#!/bin/bash
# tests2.sh <worktree folder under TEMP_DELETEABLE> <results folder> <project N|X> <test> ...: one lane of tests, one after another, 1 thread; exit codes in <results folder>/summary.txt
cd "$(dirname "$0")"; V=$PWD; W=$1; F=$2; P=$3; shift 3; mkdir -p $F; export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -w "$(realpath ../..)") OAL_WORKSPACE_ROOT="<workspace>"; cd ../../TEMP_DELETEABLE/$W
[ $P = N ] && p=solvers/pbcav_s1030/src/pbcav || p=third_party/JXfoil
for n in "$@"; do julia --startup-file=no --threads=1 --project=$p tools/tests/$n.jl > $V/$F/$n.txt 2>&1 & k=$!; sleep 0.3
  echo "$(date '+%F %T') Madrid test $W $n julia MSYS $k Windows $(cat /proc/$k/winpid) threads 1" >> $V/pids.txt; wait $k; echo "$n exit $?" >> $V/$F/summary.txt; done
