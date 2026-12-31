#!/bin/bash
# range_design.sh <name> <points for the finer meshes>: after check_design.sh: each point at lift -2 %, +2 % and 0.25 deg either side (Fine), then the finer meshes xt and xn at the given points; one GPU job at a time
cd "$(dirname "$0")"; N=$1; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
until grep -q "check_design $N done" results/chain.txt; do sleep 20; done
for p in $2; do for t in xt xn; do a=$(julia --startup-file=no range.jl $N cases $p | cut -d, -f1,2 | awk -F'[,:]' '{printf "%.6f:%s:0:0.01/0.01",($1+$5)/2,$2}'); free; TR_WALL=1500 bash run.sh ${N}${t}_p$p sections/$N/p$p.dat "$a" $t.toml; sleep 30; done; done
for p in 1 3 5 2 4 6; do a=$(julia --startup-file=no range.jl $N cases $p); free; TR_WALL=900 bash run.sh ${N}r_p$p sections/$N/p$p.dat "$a" fine.toml; sleep 60; done
julia --startup-file=no range.jl $N read | tee results/${N}_range.txt; echo "range_design $N done $(date '+%F %T')" >> results/chain.txt
