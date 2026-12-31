#!/bin/bash
# chain2.sh (after chain1): each point at the incidence that gives its target lift (target.jl), once more if the lift is off by more than 0.002; then point 1 on the Fine mesh and turbulent from the nose
cd "$(dirname "$0")"; free(){ while ls ../../TEMP_DELETEABLE/GPU_LOCK.d >/dev/null 2>&1; do sleep 10; done; }
RE=(0 3.4980e6 5.0028e6 6.0035e6 4.0008e6 6.0039e6 8.0059e6)
until grep -q "chain1 done" results/chain.txt; do sleep 10; done
near(){ julia --startup-file=no read.jl | awk -v p=p$1 -v s=$2 '$1==p && $2==s && $3=="STEADY"{t=$9;sub(/\)/,"",t);d=$7-t;if(d<0)d=-d;if(m==""||d<m)m=d} END{print (m!="" && m<=0.002) ? "yes" : "no"}'; }
one(){ free; TR_WALL=$5 bash run.sh $2 sections/p$1.dat "$3:${RE[$1]}:0$4" $6; sleep 20; }   # point, name, incidence, stations, cap, input
for p in 1 6 4 2 3 5; do
  one $p p${p}_b $(julia --startup-file=no target.jl $p) :0.01/0.01 300
  [ $(near $p trip) = yes ] || one $p p${p}_c $(julia --startup-file=no target.jl $p) :0.01/0.01 300
done
one 1 p1_fine_a $(julia --startup-file=no target.jl 1) :0.01/0.01 900 fine.toml
one 1 p1_fine_b $(julia --startup-file=no target.jl 1 fine) :0.01/0.01 900 fine.toml
one 1 p1_nose_a $(julia --startup-file=no target.jl 1) "" 300
one 1 p1_nose_b $(julia --startup-file=no target.jl 1 nose) "" 300
echo "chain2 done $(date '+%F %T')" >> results/chain.txt
