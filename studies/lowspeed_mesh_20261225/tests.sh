#!/bin/bash
# tests.sh <lane a|b> <folder>: the low-speed tests in the worktree ui1 with the new mesh, one after another (2 threads a lane); exit codes in <folder>/summary.txt
cd "$(dirname "$0")"; V=$PWD; L=$1; F=$2; mkdir -p $F; export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -m "$(realpath ../..)") OAL_WORKSPACE_ROOT="<workspace>"; cd ../../TEMP_DELETEABLE/ui1
[ "$L" = b ] && H=1 || H=2; export AIRFOIL_LOWSPEED_THREADS=$H; N=solvers/pbcav_s1030/src/pbcav; X=third_party/JXfoil
T(){ local n=$1 p=$2 o=$V/$F/$1.txt; julia --startup-file=no --threads=$H --project=$p tools/tests/$n.jl > $o 2>&1 & local k=$!; sleep 0.3
  echo "$(date '+%F %T') Madrid test $n julia MSYS $k Windows $(cat /proc/$k/winpid) threads $H" >> $V/pids.txt; wait $k; echo "$n exit $?" >> $V/$F/summary.txt; }
case $L in
 a) T pbcav_mesh_refine $N; T pbcav_airfoil_geometry $N; T pbcav_steady_march $N; T pbcav_transition $N;;
 b) T rans_acceleration $X; T pbcav_snapshot_guard $X; T lowspeed_auto_geometry $X; T lowspeed_steady_mode $X; T lowspeed_sweep $X; T lowspeed_transition $X; T lowspeed_initial_flow $X; T pbcav_native_outputs $N; T pbcav_rans_controls $N; T web_markup $X;;
esac; echo "lane $L done $(date '+%F %T')" >> $V/$F/summary.txt; cat $V/$F/summary.txt
