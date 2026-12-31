#!/bin/bash
# sweep_wave.sh "ENV assignments" ... : wave.jl (streak, side, roll; 500 steps) for each, together (at most 3 settings)
cd "$(dirname "$0")"; E=../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav; D=../../TEMP_DELETEABLE/wave; mkdir -p $D; rm -f $D/*; n=0
for a in "$@"; do n=$((n+1)); for k in streak side roll; do env $a OPENBLAS_NUM_THREADS=1 timeout 110 julia --startup-file=no --project=$E -t 1 wave.jl $k ${STEPS:-500} > $D/$n.$k.txt 2>&1 & done; done; wait
n=0; for a in "$@"; do n=$((n+1)); echo "[$a]"; for k in streak side roll; do grep -v 'mean speed' $D/$n.$k.txt | sed 's/ after [0-9]* steps, / /; s/left near the wall: //; s/mid-channel/mid/' | cut -c1-${WIDTH:-190}; done; done
