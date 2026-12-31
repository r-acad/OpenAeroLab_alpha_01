#!/bin/bash
# tests.sh <checkout> <result folder> <jobs at once>: the app and solver tests that the stall correction touches, each in its own julia, CPU only
V=$(cd "$(dirname "$0")" && pwd); R=$(cd "$1" && pwd); O=$V/results/$2; mkdir -p "$O"; cd "$R"; export OPENBLAS_NUM_THREADS=1 AIRFOIL_LOWSPEED_THREADS=4
J=third_party/JXfoil; S=solvers/pbcav_s1030/src/pbcav
L="$J:lowspeed_transition:4 $S:pbcav_transition:4 $J:lowspeed_sweep:2 $S:pbcav_steady_march:2 $S:pbcav_separation:2 $J:pbcav_snapshot_guard:1 $J:lowspeed_steady_mode:2 $J:section_design:2 $J:section_evidence:1 $J:web_markup:1 $J:aero_lab_markup:1 $J:airfoil_workflow_component:1 $J:lowspeed_auto_geometry:1 $J:lowspeed_native_cache:1 $J:solver_fidelity:1 $J:job_progress:1 $S:pbcav_sst_inner:2 $S:pbcav_rans_controls:2 $S:pbcav_native_outputs:1 $S:pbcav_line_split:1 $J:lowspeed_initial_flow:2"
for q in $L; do IFS=: read -r p t h <<< "$q"; while [ $(jobs -rp | wc -l) -ge $3 ]; do sleep 1; done
  ( t0=$(date +%s); julia --startup-file=no --threads=$h --project=$p tools/tests/$t.jl > "$O/$t.txt" 2>&1 & k=$!; sleep 0.5; echo "$(date '+%F %T') Madrid test $t julia MSYS $k Windows $(cat /proc/$k/winpid 2>/dev/null) threads $h OPENBLAS 1" >> "$V/pids.txt"; wait $k; echo "$t exit $? $(( $(date +%s)-t0 )) s" >> "$O/_summary.txt" ) &
done; wait; echo "end $(date '+%F %T')" >> "$O/_summary.txt"
