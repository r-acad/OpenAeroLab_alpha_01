#!/bin/bash
# Show that the new tests see the faults of plant.jl: one copy per fault of the worktree oq2 as it stands, one test on each.
# usage: faults.sh <fault>:<test> [...]    the test named for a fault must FAIL IN A CHECK (a test that cannot even start proves nothing); "none" must pass
cd "$(dirname "$0")"; V=$(pwd -W); W=$V/../../TEMP_DELETEABLE; mkdir -p results/faults
for p in "$@"; do
  f=${p%%:*}; t=${p##*:}; D=$W/oq_faults/$f; rm -rf "$D"; mkdir -p "$D/tools"
  cp -r $W/oq2/src "$D/"; cp -r $W/oq2/tools/tests "$D/tools/"
  julia --startup-file=no plant.jl "$D/src/octree_q19/src" $f > /dev/null || continue
  t0=$(date +%s); L=results/faults/${f}_$t.log
  (cd "$D" && OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1 Q19_TEST_ONLY=$([ $t = octree_step ] && echo G1.1) nice -n 10 julia --startup-file=no -t 1 --project=src/octree_q19 tools/tests/q19_$t.jl) > $L 2>&1; rc=$?
  n=$(grep -c ': Test Failed' $L); e=$(grep -ci 'Error During Test\|SystemError\|UndefVar\|MethodError' $L)
  if [ $n -gt 0 ]; then v="SEEN by $n checks"; elif [ $rc = 0 ]; then v="passes"; else v="DID NOT RUN"; fi
  echo "$(date '+%T') $f, q19_$t, $(( $(date +%s) - t0 )) s: $v, $e errors. $(grep ': Test Failed' $L | sed 's/: Test Failed.*//' | sort | uniq -c | tr -s ' ' | cut -c1-120 | tr '\n' ';')"
  rm -rf "$D"
done
