#!/bin/bash
# run_flap3.sh : after the finer mesh and the 40-degree polar (third "ended: run_me" in done.txt): laminar noses at 40 degrees, the Lockheed layouts C1 and B4 at Re 0.62e6, the flap at 60 degrees, then the remaining control-power sweeps
cd "$(dirname "$0")"; echo "$(date '+%F %T') Madrid run_flap3.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
until [ "$(grep -c '^ended: run_me' results/hybrid/done.txt)" -ge 3 ]; do sleep 20; done
LAM="0.05,0.05;0.10,0.50" bash run_me.sh gaw1_40f:0,4,8:_lam
RE=0.62e6 bash run_me.sh gaw1_C1:0,2,4,6,7,8,9,10:_re062 gaw1_B4:0,2,4,6,8,9,10,11,12:_re062
bash run_me.sh gaw1_60:0,2,3,4,5,6,7:
exec bash run_cp2.sh d20_griffin_h1c:h1 d30_griffin_h1:h1 d20_plain_h1:h1 d0_plain_h1:h1s d30_plain_h1:h1 d20_griffin_h2:h2
