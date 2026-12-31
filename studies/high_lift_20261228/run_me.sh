#!/bin/bash
# run_me.sh <mesh name>:<angles>:<tag> ...: several elements on the mixed mesh (worktree me1, not to be changed while this runs) on the graphics card, one after another; waits for the card and for the processor runs of t3.jl to end
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/me1"); export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400 BACKEND=cuda WALL=${WALL:-600}
echo "$(date '+%F %T') Madrid run_me.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
for a in "$@"; do IFS=: read -r n al tag <<< "$a"; while [ -d "$T/GPU_LOCK.d" ]; do sleep 3; done
  TAG=$tag julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav hybrid/run_me.jl $R "$(cygpath -m "$T/lam_s")" "$(cygpath -m "$PWD/inputs/std.toml")" "$(cygpath -m "$T/hl_meshes/$n.jls")" $al > results/hybrid/me_$n$tag.log 2>&1 < /dev/null & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid run_me.jl $n $al (me1) julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$n$tag exit $? $(date '+%F %T')" >> results/hybrid/done.txt; sleep 60
done; echo "ended: run_me $(date '+%F %T')" >> results/hybrid/done.txt
