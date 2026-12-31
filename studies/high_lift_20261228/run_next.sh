#!/bin/bash
# run_next.sh : after the last two control sweeps (d20_griffin_h2, n65n_d10): the hump (step 2 of the box), then 30P-30N on the finer mesh
cd "$(dirname "$0")"; V=$PWD; echo "$(date '+%F %T') Madrid run_next.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q "^d20_griffin_h2 exit" results/sweeps/done.txt && grep -q "^n65n_d10 exit" results/sweeps/done.txt; do sleep 30; done; sleep 90
(cd ../lbm_hump_20261229; bash card.sh results/code_v2 list2.txt)
bash "$V/run_30f.sh"
echo "ended: run_next $(date '+%F %T')" >> results/sweeps/done.txt
