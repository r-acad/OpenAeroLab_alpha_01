#!/bin/bash
# chain_gpu.sh <list> : waits until the three stall chains have ended (user, 28 Dec: "start step 1 when the stall runs finish"), then the channel runs of the list on the card, one at a time under the shared lock, with a pause of 90 s between them. Lines: name key=value ...
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; L=$T/GPU_LOCK.d; E=../../TEMP_DELETEABLE/mg1/solvers/pbcav_s1030/src/pbcav; CODE=${CODE:-results/code_v1}; export OPENBLAS_NUM_THREADS=1; mkdir -p results/logs
echo "$(date '+%F %H:%M:%S') chain_gpu.sh $1 bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^unsteady2 ended" ../drag_deficit_20261228/results/done.txt 2>/dev/null && grep -q "^ended: 0012_plain_more" ../stall_test_set_20261227/results/sweeps/done.txt; do sleep 20; done
grep -vE '^#|^$' "$1" | while read -r n rest; do grep -q "^$n exit 0" results/done.txt && continue
  until mkdir "$L" 2>/dev/null; do sleep 60; done; echo "LBM box channel test $n (validation/lbm_box_20261228/chain_gpu.sh, bash $$); started $(date -u +%FT%TZ)" > "$L/owner.txt"
  julia --startup-file=no --threads=2 --project=$E $CODE/channel.jl $n device=cuda $rest > results/logs/$n.log 2>&1 < /dev/null & P=$!; sleep 1; echo "$(date '+%F %T') Madrid channel.jl $n julia MSYS $P Windows $(cat /proc/$P/winpid) threads 2" >> pids.txt
  wait $P; echo "$n exit $? $(date '+%F %H:%M:%S')" >> results/done.txt; rm -f "$L/owner.txt"; rmdir "$L"; sleep 90
done; echo "ended: gpu $1 $(date '+%F %H:%M:%S')" >> results/done.txt
