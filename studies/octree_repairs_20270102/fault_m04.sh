#!/bin/bash
# fault_m04.sh : the amended test against the package as it is and with fault m04, in a copy of its own
cd "$(dirname "$0")"; V=$PWD; P=$(cd ../..; pwd); T=$P/TEMP_DELETEABLE; M=$T/oq_m04; R=$P/memory/project_docs/_records/2027-01-01_reviews/R; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -m $M/private); mkdir -p $M/private; : > results/round3/fault_m04.txt
for m in none m04; do rm -rf $M/src $M/tools; cp -r $T/oq2/src $T/oq2/tools $M/; [ $m = none ] || julia --startup-file=no $R/plant.jl $(cygpath -m $M) $m >> results/round3/fault_m04.txt 2>&1 || exit 1
[ "$1" = quick ] && { f=$M/tools/tests/q19_outer_faces.jl; { sed -n "1,$(( $(grep -n "^@testset" $f | head -1 | cut -d: -f1) - 1 ))p" $f; sed -n "/^@testset \"what is handed over/,/^end/p" $f; } > $M/short.jl; mv $M/short.jl $f; }
(cd $M; nice -n 5 julia --startup-file=no --threads=1 --project=src/octree_q19 tools/tests/q19_outer_faces.jl) > results/round3/faults/${m}_old_time.txt 2>&1; echo "$m: exit $?; $(grep 'Test Failed at' results/round3/faults/${m}_old_time.txt | sed 's/: Test Failed.*//' | sort | uniq -c | tr '\n' ';')" >> results/round3/fault_m04.txt; done; rm -rf $M
