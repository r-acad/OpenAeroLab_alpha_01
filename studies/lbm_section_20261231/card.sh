#!/bin/bash
# card.sh LIST: runs of code/section.jl on the card, one at a time under the shared lock, 90 s pause after each. LIST lines: name key=value ...  The code used is the frozen copy code_<list name>, made at the start.
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; L=$T/GPU_LOCK.d; E=$(cygpath -m $T/mg1/solvers/pbcav_s1030/src/pbcav); C=code_$(basename "$1" .txt); [ -e $C ] || cp -r code $C; export OPENBLAS_NUM_THREADS=1; mkdir -p results/logs
echo "$(date '+%F %T') Madrid card.sh $1 ($C) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
grep -vE '^#|^$' "$1" | while read -r n rest; do grep -q "^$n exit 0" results/done.txt 2>/dev/null && continue
  until mkdir "$L" 2>/dev/null; do sleep 15; done; echo "LBM section $n (validation/lbm_section_20261231/card.sh, bash $$); started $(date -u +%FT%TZ)" > "$L/owner.txt"
  julia --startup-file=no --threads=4 --project=$E $C/section.jl $n device=cuda $rest > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1; echo "$(date '+%F %T') Madrid section.jl $n julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4" >> pids.txt
  wait $P; x=$?; echo "$n exit $x $(date '+%F %T')" >> results/done.txt; rm -f "$L/owner.txt"; rmdir "$L"; sleep 90
done; echo "ended: card $1 $(date '+%F %T')" >> results/done.txt
