#!/bin/bash
# faults_r.sh : plants reviewer R's faults (plant.jl of that review) one at a time in a copy of oq2 and runs the tests of round 3 that should see them (rule S18)
cd "$(dirname "$0")"; V=$PWD; P=$(cd ../..; pwd); T=$P/TEMP_DELETEABLE; M=$T/oq_mut; R=$P/memory/project_docs/_records/2027-01-01_reviews/R; OUT=$V/results/round3/faults.txt
export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1 LUDWIG_PRIVATE_ROOT=$(cygpath -m $T/oq_mut/private); mkdir -p $M/private $V/results/round3/faults
one(){ m=$1; shift; rm -rf $M/src $M/tools; cp -r $T/oq2/src $T/oq2/tools $M/
  if [ $m = none ]; then echo "none: the package as it is" >> $OUT; else julia --startup-file=no $R/plant.jl $(cygpath -m $M) $m >> $OUT 2>&1 || { echo "$m: NOT PLANTED" >> $OUT; return; }; fi
  for t in "$@"; do (cd $M; nice -n 5 julia --startup-file=no --threads=2 --project=src/octree_q19 tools/tests/$t.jl) > $V/results/round3/faults/${m}_$t.txt 2>&1; c=$?
    echo "    $t: exit $c, $(grep -c 'Test Failed at\|Error During Test at' $V/results/round3/faults/${m}_$t.txt) failed checks: $(grep 'Test Failed at\|Error During Test at' $V/results/round3/faults/${m}_$t.txt | sed 's/: Test Failed.*//; s/: Error During.*//' | sort | uniq -c | tr '\n' ';' | cut -c1-260)" >> $OUT; done; }
echo "$(date '+%F %T') Madrid faults_r.sh, task of the session, 2 threads, copy oq_mut" >> pids.txt; : > $OUT
for t in q19_outer_faces q19_loads q19_resume; do julia --startup-file=no $P/tools/handover/parsecheck.jl $(cygpath -m $T/oq2/tools/tests/$t.jl) > /dev/null || { echo "$t.jl does not parse" >> $OUT; exit 1; }; done
one none q19_outer_faces q19_loads q19_resume
[ $(grep -c ": exit 0, 0 failed" $OUT) = 3 ] || { echo "the copy without a fault does not pass: nothing is judged" >> $OUT; exit 1; }
one m02 q19_outer_faces; one m03 q19_loads; one m04 q19_outer_faces; one m06 q19_outer_faces; one m08 q19_loads; one m10 q19_loads; one m09 q19_resume; one m11 q19_outer_faces; one m15 q19_loads
echo "ended $(date '+%F %T')" >> $OUT
