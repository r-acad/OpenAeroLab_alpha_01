#!/bin/bash
# the app-side and mesh tests of the branch, three at a time with four threads
cd <workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/el1; export OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -m $PWD/../..) OAL_WORKSPACE_ROOT=<workspace>
O=../fx/tl/out3; mkdir -p $O; rm -f $O/done.txt; export O
one(){ julia --startup-file=no --threads=4 --project=$1 tools/tests/$2 > $O/$(basename $2 .jl).log 2>&1; x=$?; echo "$2 exit $x $(date '+%T')" >> $O/done.txt; }; export -f one
S=solvers/pbcav_s1030/src/pbcav; J=third_party/JXfoil; A=apps/airfoil_web
printf '%s\n' "$S pbcav_airfoil_geometry.jl" "$S pbcav_mesh_refine.jl" "$S pbcav_snapshot_guard.jl" "$S pbcav_farfield_outflow.jl" "$S pbcav_line_split.jl" "$J lowspeed_transition.jl" "$J lowspeed_sweep.jl" "$A lowspeed_auto_geometry.jl" "$J lowspeed_initial_flow.jl" "$A lowspeed_steady_mode.jl" "$J lowspeed_native_cache.jl" "$J lowspeed_gpu_code.jl" "$J section_design.jl" "$A airfoil_workflow_component.jl" "$A web_markup.jl" "$A airfoil_dat_import.jl" "$J airfoil_newton_method.jl" "$J airfoil_experimental_admission.jl" "$J airfoil_nurbs.jl" | xargs -P 3 -I{} bash -c 'one {}'; echo all done >> $O/done.txt
