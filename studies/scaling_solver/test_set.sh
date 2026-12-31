#!/bin/bash
# test_set.sh <folder name> <lane a|b|c>: the tests that the low-speed solver and the app's low-speed part touch, on the processor, one after another; exit codes in summary.txt
O=$(cd "$(dirname "$0")" && pwd)/results/$1; mkdir -p "$O"; cd "$(dirname "$0")/../../../01_PUBLIC_PROJECT_REPOSITORY"; export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=4
S=solvers/pbcav_s1030/src/pbcav; J=third_party/JXfoil
case $2 in
 a) L="$S:pbcav_steady_march";;
 b) L="$S:pbcav_coupled_fgmres $S:pbcav_line_split $S:pbcav_farfield_outflow $S:pbcav_native_outputs $S:pbcav_rans_controls $S:pbcav_snapshot_guard $S:pbcav_sst_inner $S:pbcav_airfoil_geometry $J:lowspeed_gpu_code $J:lowspeed_native_cache";;
 c) L="$J:web_markup $J:airfoil_workflow_component $J:rans_acceleration $J:lowspeed_auto_geometry $J:airfoil_result_locations $J:lowspeed_transition $J:lowspeed_steady_mode $J:lowspeed_initial_flow $J:lowspeed_sweep $J:job_cancellation $J:solver_fidelity $J:timed_snapshots $J:airfoil_experimental_admission";;
esac
for q in $L; do p=${q%%:*}; t=${q##*:}; t0=$(date +%s); julia --startup-file=no --threads=${3:-4} --project=$p tools/tests/$t.jl > "$O/$t.txt" 2>&1 & k=$!; echo "$(date '+%F %T') Madrid test $t julia MSYS $k Windows $(cat /proc/$k/winpid) threads ${3:-4} OPENBLAS 1" >> "$O/../../pids.txt"; wait $k; e=$?; echo "$t exit $e $(( $(date +%s)-t0 )) s" >> "$O/summary.txt"; done
