#!/bin/bash
# Every test of the octree solver and of Aero Lab on one worktree, two streams; each log's own summary is counted.
# usage: suite.sh <worktree under TEMP_DELETEABLE> <result file>
cd "$(dirname "$0")"; V=$(pwd -W); W=$V/../../TEMP_DELETEABLE/$1; OUT=$V/results/$2; L=$V/../../TEMP_DELETEABLE/oq5_scratch/suite; mkdir -p "$L"; : > "$OUT"
export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1 LUDWIG_PRIVATE_ROOT="$(cd ../.. && pwd -W)"
cd "$W" || exit 1; echo "commit $(git log --oneline -1)" >> "$OUT"
one() { n=$1; p=src/octree_q19; case " q19_memory_admission q19_octree_app q19_output_cadence " in *" $n "*) p=third_party/JXfoil;; esac; case $n in aero_*) p=third_party/JXfoil;; esac
  s=$(date +%s); nice -n 5 julia --startup-file=no -t 1 --project=$p tools/tests/$n.jl > "$L/$n.log" 2>&1; rc=$?
  echo "$(date '+%T') $n exit $rc, $(( $(date +%s) - s )) s: $(grep -c '^Test Summary' "$L/$n.log") test sets, failed or broken: $(grep -ci 'Test Failed\|Error During Test\|LoadError\|Broken' "$L/$n.log")" >> "$OUT"; }
names=$(ls tools/tests/q19_*.jl tools/tests/aero_*.jl | xargs -n1 basename | sed 's/\.jl$//' | grep -v "geometry_helpers\|case_file_keys")
i=0; a=""; b=""; for n in $names; do i=$((i+1)); [ $((i%2)) = 0 ] && a="$a $n" || b="$b $n"; done
(for n in $a; do one $n; done) & (for n in $b; do one $n; done) & wait
echo "asked: $(echo $names | wc -w), ended: $(grep -c ' exit ' "$OUT"), exit 0: $(grep -c ' exit 0,' "$OUT")" | tee -a "$OUT"
