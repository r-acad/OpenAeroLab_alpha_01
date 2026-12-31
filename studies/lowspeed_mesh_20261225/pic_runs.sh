#!/bin/bash
# pic_runs.sh: NACA 2412 at 8 degrees, Re 3e6, turbulent from the nose, Standard mesh, through the app itself: the version before (worktree lam1) and with the new mesh (ui1), for the before/after picture; after the mesh queue
cd "$(dirname "$0")"; T=$(realpath ../../TEMP_DELETEABLE); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=2; mkdir -p $T/mesh_root
until grep -q "run_queue done" pids.txt; do sleep 20; done
run(){ while [ -d $T/GPU_LOCK.d ]; do sleep 5; done; local R=$(cygpath -m $T/$2); julia --startup-file=no --project=$R/third_party/JXfoil ../laminar_transition/app_run.jl $R "$(cygpath -m $T/mesh_root)" naca4:2412 2412 8 3.0e6 turbulent 9 "$(cygpath -m $T/mesh_pic_$1)" > app_$1.txt 2>&1 & local P=$!; sleep 1
  echo "$(date '+%F %T') Madrid app $1 julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt; wait $P; grep "^APP\|ERROR" app_$1.txt; sleep 60; }
run old lam1; run new ui1; ls $T/mesh_pic_old $T/mesh_pic_new | head -40; echo "pic_runs done $(date '+%F %T')"
