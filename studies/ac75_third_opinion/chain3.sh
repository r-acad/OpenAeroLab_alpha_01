#!/bin/bash
# chain3.sh (25 Dec, after chain2): the Fine mesh at points 2 to 6, one run each at the Standard mesh's target incidence (the review's finding 5: point 1 moved by 0.032 deg, above the 0.02 allowed);
# then point 1 on two finer meshes at the incidence of p1_fine_a: xt = 1.5 times the cells along the wall and the wake, xn = finer grading away from the wall
cd "$(dirname "$0")"; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
RE=(0 3.4980e6 5.0028e6 6.0035e6 4.0008e6 6.0039e6 8.0059e6)
one(){ free; TR_WALL=$4 bash run.sh $2 sections/p$1.dat "$3:${RE[$1]}:0:0.01/0.01" $5; sleep 20; }   # point, name, incidence, cap, input
for p in 4 2 3 5 6; do one $p p${p}_fine_a $(julia --startup-file=no target.jl $p) 900 fine.toml; done
echo "chain3 fine done $(date '+%F %T')" >> results/chain.txt
A=$(grep -h "^CASE" results/p1_fine_a.txt >/dev/null && ls results/p1_fine_a | sed -n 's/^surface_\([0-9.]*\)_.*/\1/p')
one 1 p1_xt_a $A 1500 xt.toml
one 1 p1_xn_a $A 1500 xn.toml
echo "chain3 done $(date '+%F %T')" >> results/chain.txt
