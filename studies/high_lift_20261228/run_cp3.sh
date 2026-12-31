#!/bin/bash
# run_cp3.sh : the remaining control sweeps, after every flap run has ended ("ended: run_flap4" in done.txt), as the user wants the slotted flap first
cd "$(dirname "$0")"; echo "$(date '+%F %T') Madrid run_cp3.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until grep -q '^ended: run_flap4' results/hybrid/done.txt; do sleep 20; done; sleep 60
exec bash run_cp2.sh d30_griffin_h1:h1 d20_plain_h1:h1 d0_plain_h1:h1s d30_plain_h1:h1 d20_griffin_h2:h2
