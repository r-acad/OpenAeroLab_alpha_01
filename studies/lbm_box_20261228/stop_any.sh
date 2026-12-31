#!/bin/bash
# stop_any.sh <list file> <why>: stop a screen.sh or trial.sh batch of mine: the script whose process number is recorded in pids.txt for that list, and only its own descendants
cd "$(dirname "$0")"; P=$(grep "[a-z]*\.sh $1 bash" pids.txt | tail -1 | sed 's/.* bash \([0-9]*\) windows.*/\1/'); [ -n "$P" ] && [ -d /proc/$P ] || { echo "no running batch for $1"; exit 1; }
tr '\0' ' ' < /proc/$P/cmdline | grep -q "\.sh $1" || { echo "process $P is something else"; exit 1; }
kids() { for p in /proc/[0-9]*; do [ "$(cat $p/ppid 2>/dev/null)" = "$1" ] && { echo $(basename $p); kids $(basename $p); }; done; }
A="$P $(kids $P)"; echo "stopping $A"; kill $A 2>/dev/null; sleep 1; kill -9 $A 2>/dev/null
echo "$(date '+%F %H:%M:%S') $1 stopped by hand ($A): $2" >> pids.txt; echo "ended: $1 $(date '+%F %H:%M:%S') stopped by hand" >> results/done.txt
