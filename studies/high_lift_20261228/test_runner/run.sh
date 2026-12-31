#!/bin/bash
# all test files of the changed solver, four at a time with four threads
cd <workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/el1; export OPENBLAS_NUM_THREADS=1; PJ=$(cygpath -m $PWD/solvers/pbcav_s1030/src/pbcav); O=../fx/tl/out; mkdir -p $O; rm -f $O/done.txt
one(){ julia --startup-file=no --threads=4 --project=$PJ $1 > $O/$(basename $1 .jl).log 2>&1; x=$?; echo "$(basename $1) exit $x $(date +%T)" >> $O/done.txt; }; export -f one; export PJ O
printf '%s\n' ../fx/tl/el_b.jl tools/tests/pbcav_spalart.jl tools/tests/pbcav_separation.jl tools/tests/pbcav_steady_march.jl tools/tests/pbcav_transition.jl tools/tests/pbcav_rans_controls.jl tools/tests/pbcav_coupled_fgmres.jl tools/tests/pbcav_sst_inner.jl tools/tests/pbcav_native_outputs.jl | xargs -P 3 -I{} bash -c 'one {}'; echo all done >> $O/done.txt
