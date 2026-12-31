#!/bin/bash
# next35.sh: when the running case of screen33 has ended, stop that series (code without the lattice correction) and start screen35 with code_v27
cd "$(dirname "$0")"; echo "$(date '+%F %H:%M:%S') next35.sh bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
C=$(tail -1 <(ls -tr results/logs/z_*.log)); C=$(basename $C .log); until grep -q "^$C exit" results/done.txt; do sleep 5; done
bash stop_any.sh screen33.txt "replaced by screen35 with the lattice correction"; CODE=results/code_v27 exec bash chain_gpu.sh screen35.txt
