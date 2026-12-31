#!/bin/bash
# wait_c50s.sh: after c25 and l50, the three hardest points of c50 cut from its fitted curve (sections/c50s, export_curve.jl) by verify.sh
cd "$(dirname "$0")"; until grep -q "c25_p6 exit" results/verify.log && grep -q "l50_p4 exit" results/verify.log; do sleep 15; done; bash verify.sh c50s:1 c50s:3 c50s:6
