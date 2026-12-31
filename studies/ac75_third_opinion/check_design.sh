#!/bin/bash
# check_design.sh <A1 folder> <tag> <name>: the six sections of an exported design in Airfoil Lab's low-speed solver at the required lifts (Fine mesh unless INPUT names another input, trips at 0.01 c, at most three runs a point), then the table
cd "$(dirname "$0")"; N=$3; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
julia --startup-file=no design_sections.jl "$1" $2 sections/$N || exit 1
RE=(0 3.5e6 5.0e6 6.0e6 4.0e6 6.0e6 8.0e6); G=(0 1.6600 0.5969 -0.0319 1.1213 0.0406 -0.1305)      # first guesses: iteration 42's on the Fine mesh, file frame
for p in ${POINTS:-1 4 2 3 5 6}; do c=$(sed -n $((p+1))p sections/$N/frame.csv | cut -d, -f2); re=$(awk -v r=${RE[$p]} -v c=$c 'BEGIN{printf "%.4fe6",r*c/1e6}')
  for i in 1 2 3; do a=$(julia --startup-file=no read_design.jl $N next $p ${G[$p]}); [ "$a" = done ] && break; free; TR_WALL=900 bash run.sh ${N}_p${p}_$i sections/$N/p$p.dat "$a:$re:0:0.01/0.01" ${INPUT:-fine.toml}; sleep 20; done
done
julia --startup-file=no read_design.jl $N | tee results/${N}_table.txt; echo "check_design $N done $(date '+%F %T')" >> results/chain.txt
