#!/bin/bash
# band_check.sh <case folder under TEMP/speed>...: a short run of each prepared copy of the box (code/ inside), all at once
T=$(cd "$(dirname "$0")" && pwd)/../../../TEMP_DELETEABLE; E=$(cygpath -m $T/mg1/solvers/pbcav_s1030/src/pbcav); export OPENBLAS_NUM_THREADS=1
for v in "$@"; do (cd $T/speed/$v && timeout 110 julia --startup-file=no --threads=6 --project=$E code/hump.jl same m=64 units=0.12 block=0.12 every=6 slim=0.02 soft=1 law=1 fine=0.3:1.3:0.3,0.5:1.0:0.22 > out.txt 2>&1) & done; wait
