#!/bin/bash
# queue2.sh: after c25's point 3 (last of the old queue wanted), one queue: c50 as its fitted curve (c50s: points 1, 3, 6), then the two shapes of the present thickness found with the anchored law (scan4.jl):
# l50b (0.5 degrees, required lifts x 0.90) and c25b (0.25 degrees, full lifts), hardest points first
cd "$(dirname "$0")"; until grep -q "c25_p3 exit" results/verify.log; do sleep 3; done
for p in /proc/[0-9]*; do n=${p#/proc/}; if [ "$(cat $p/ppid 2>/dev/null)" = 31982 ] && tr '\0' ' ' < $p/cmdline 2>/dev/null | grep -q "verify.sh c50:1"; then kill $n; echo "$(date '+%F %T') Madrid verify.sh (c50, c25) MSYS $n stopped after c25_p3: the shape fails at point 1 and is replaced (scan4.jl)" >> pids.txt; fi; done
sleep 45; until [ -s sections/l50b/cases.txt ] && [ -s sections/c25b/cases.txt ]; do sleep 5; done
bash verify.sh c50s:1 l50b:1 c50s:3 l50b:3 c50s:6 c25b:1 l50b:6 l50b:5 c25b:3 l50b:2 l50b:4 c25b:5 c25b:6 c25b:2 c25b:4
