#!/bin/bash
# card.sh CODE LIST : runs of hump.jl on the card, one at a time under the shared lock, 90 s pause after each. LIST lines: name key=value ...  CODE: folder with the frozen sources
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; L=$T/GPU_LOCK.d; E=$(cygpath -m $T/mg1/solvers/pbcav_s1030/src/pbcav); CODE=$1; export OPENBLAS_NUM_THREADS=1; mkdir -p results/logs
echo "$(date '+%F %H:%M:%S') card.sh $1 $2 bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
grep -vE '^#|^$' "$2" | while read -r n rest; do grep -q "^$n exit 0" results/done.txt 2>/dev/null && continue
  until mkdir "$L" 2>/dev/null; do sleep 15; done; echo "LBM hump $n (validation/lbm_hump_20261229/card.sh, bash $$); started $(date -u +%FT%TZ)" > "$L/owner.txt"
  julia --startup-file=no --threads=2 --project=$E $CODE/hump.jl $n device=cuda $rest > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1; echo "$(date '+%F %T') Madrid hump.jl $n julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt
  wait $P; x=$?; echo "$n exit $x $(date '+%F %H:%M:%S')" >> results/done.txt; rm -f "$L/owner.txt"; rmdir "$L"; sleep 90
done; echo "ended: card $2 $(date '+%F %H:%M:%S')" >> results/done.txt
