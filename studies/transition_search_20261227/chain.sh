#!/bin/bash
# chain.sh: the runs of T1 to T3 when the hydrofoil's last point (c25bf_p6) is done
cd "$(dirname "$0")"; until grep -q "c25bf_p6 exit" ../ac75_angle_20261226/results/verify.log; do sleep 20; done; bash run.sh T1 T2 T3
