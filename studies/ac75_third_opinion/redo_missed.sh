#!/bin/bash
# redo_missed.sh <name>: after range_design.sh, run again what had no turn on the graphics card (the lock's one-hour limit): the finer mesh xn at point 3, and any range run without results; then the table again
cd "$(dirname "$0")"; N=$1; export AIRFOIL_GPU_LOCK_MAX_WAIT=14400; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
until grep -q "range_design $N done" results/chain.txt; do sleep 20; done
for p in 3 1; do for t in xn xt; do grep -q "^CASE.*STEADY" results/${N}${t}_p$p.txt 2>/dev/null && continue; a=$(julia --startup-file=no range.jl $N cases $p | cut -d, -f1,2 | awk -F'[,:]' '{printf "%.6f:%s:0:0.01/0.01",($1+$5)/2,$2}'); free; TR_WALL=1500 bash run.sh ${N}${t}_p$p sections/$N/p$p.dat "$a" $t.toml; sleep 60; done; done
for p in 1 3 5 2 4 6; do grep -q "^CASE" results/${N}r_p$p.txt 2>/dev/null && continue; a=$(julia --startup-file=no range.jl $N cases $p); free; TR_WALL=900 bash run.sh ${N}r_p$p sections/$N/p$p.dat "$a" fine.toml; sleep 60; done
julia --startup-file=no range.jl $N read | tee results/${N}_range.txt; echo "redo_missed $N done $(date '+%F %T')" >> results/chain.txt
