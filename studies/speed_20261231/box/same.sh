#!/bin/bash
# same.sh <code dir> [threads]: the small hump case on the processor; its three result files against those of code_v12, byte by byte
cd "$(dirname "$0")"; T=$PWD/../../../TEMP_DELETEABLE; c=$PWD/$1; d=$T/speed/box_${1#code_v}; mkdir -p $d; [ -e $d/reference ] || cp -r reference $d/; rm -f $d/results/runs/same.bin $d/results/runs/same_2.bin $d/results/runs/same_3.bin; export OPENBLAS_NUM_THREADS=1
(cd $d && timeout 110 julia --startup-file=no --threads=${2:-8} --project=$(cygpath -m $T/mg1/solvers/pbcav_s1030/src/pbcav) $(cygpath -m $c)/hump.jl same m=40 units=1 block=0.5 every=5 slim=0.02 soft=1 law=1 fine=0.35:1.25:0.2,0.55:0.9:0.16 > out.txt 2>&1)
grep -vE "^\s*(@|\[)" $d/out.txt | tail -n 5 | cut -c1-330; for k in "" _2 _3; do cmp $d/results/runs/same$k.bin $T/speed/box_12/results/runs/same$k.bin && echo "same$k: identical"; done
