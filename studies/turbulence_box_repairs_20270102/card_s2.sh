#!/bin/bash
# card_s2.sh : rule T13b. A short run over the hump with a patch and law=1, no random eddies, on the processor and on the card; compare_s.jl reads both
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; L=$T/GPU_LOCK.d; D=$T/tb_card2; rm -rf $D; mkdir -p $D; export OPENBLAS_NUM_THREADS=1; B=$(cygpath -m $T/tb1/solvers/turbulence_box); O=$V/results/card_s2.txt; : > $O
echo "$(date '+%F %T') machine clock, card_s2.sh (MSYS $$, 2 threads)" >> pids.txt
run(){ (cd $D && exec nice -n 5 julia --startup-file=no --threads=2 --project=$(cygpath -m $T/tb1/solvers/pbcav_s1030/src/pbcav) $B/hump.jl $1 device=$2 m=80 x0=-0.6 x1=1.7 span=0.1 units=3 block=1 every=5 eddies=0 law=1 law0=1 fine=0.35:1.25:0.2) > $V/results/card_s2_$1.log 2>&1 < /dev/null; echo "$1 exit $? $(date '+%F %T')" >> $O; }
CUDA_VISIBLE_DEVICES=-1 run cpu cpu
until mkdir "$L" 2>/dev/null; do sleep 20; done; echo "turbulence box, short check (validation/turbulence_box_repairs_20270102/card_s2.sh); started $(date '+%F %T') machine clock" > $L/owner.txt
run card cuda; rm -f $L/owner.txt; rmdir $L
julia --startup-file=no compare_s.jl $(cygpath -m $D)/results/runs >> $O 2>&1; echo "ended" >> $O
