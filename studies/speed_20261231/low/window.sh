#!/bin/bash
# window.sh: does a longer acceleration window (60 instead of 30) shorten the steady march? Different sections and angles, coarse meshes on the processor, two runs at a time with 4 threads each. Results in low/window/<tag>/
D=$(cd "$(dirname "$0")/.." && pwd); DW=$(cygpath -m $D); P=$(cd $D/../.. && pwd)
cp -r $P/TEMP_DELETEABLE/sp1/solvers/pbcav_s1030 $P/TEMP_DELETEABLE/speed/pbcav_window 2>/dev/null; mkdir -p $D/low/window; cd $P/validation/steady_solver
export OPENBLAS_NUM_THREADS=1 SOLVER=$(cygpath -m $P/TEMP_DELETEABLE/speed/pbcav_window) OUTROOT=$DW/low/window
one(){ t=$1; shift; echo "$(date '+%F %T') Madrid window.sh bench.jl $t bash $BASHPID threads 4" >> $D/pids.txt; julia --startup-file=no --threads=4 --project=$SOLVER/src/pbcav bench.jl $t "$@" > $OUTROOT/$t.out 2>&1; echo "$t exit $? $(date '+%F %T')"; }
pair(){ t=$1; shift; one ${t}_m30 "$@" & one ${t}_m60 "$@" anderson=60 & wait; }
pair lab10 lab steady alpha=10 drop=1 cap=600
pair n4412_4 ch:n4412 steady alpha=4 drop=2 cap=600
pair n4412_14 ch:n4412 steady alpha=14 drop=2 cap=600
pair flap10 ch:n4412f steady alpha=10 drop=2 cap=600
pair g4412_16 ch:g4412 steady alpha=16 drop=2 cap=600
