#!/bin/bash
cd <workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 TRSTEPS=170; T=$(cygpath -m $PWD); M=<workspace>/01_PUBLIC_PROJECT_REPOSITORY; rm -f fx/tl/b2_*.log
for r in $T/el1 $M; do n=$(basename $r); (ONLY=transition julia --startup-file=no --threads=2 --project=$r/solvers/pbcav_s1030/src/pbcav fx/tl/bits2.jl $r > fx/tl/b2_tr_$n.log 2>&1; ONLY=15 julia --startup-file=no --threads=2 --project=$r/solvers/pbcav_s1030/src/pbcav fx/tl/bits2.jl $r > fx/tl/b2_15_$n.log 2>&1) & done; wait; cat fx/tl/b2_*.log | cut -c1-160
