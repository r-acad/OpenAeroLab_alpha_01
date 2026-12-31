#!/bin/bash
# sweep_stab.sh "ENV assignments" ... : stab.jl for each, all at once (at most 10), one line each
cd "$(dirname "$0")"; E=../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav; D=../../TEMP_DELETEABLE/stab; mkdir -p $D; rm -f $D/*; n=0
for a in "$@"; do n=$((n+1)); env $a OPENBLAS_NUM_THREADS=1 timeout 110 julia --startup-file=no --project=$E -t 1 ${SCRIPT:-stab.jl} ${ARG:-} ${ARG2:-} > $D/$n.txt 2>&1 & done; wait
n=0; for a in "$@"; do n=$((n+1)); echo "[$a] $(grep -v '^ \|^Stack\|^in exp\|mean speed' $D/$n.txt | sed 's/^[^:]*: //' | cut -c1-${WIDTH:-300} | head -${LINES_:-2})"; done
