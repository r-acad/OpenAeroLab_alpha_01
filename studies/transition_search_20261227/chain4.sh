#!/bin/bash
# chain4.sh: the second form of the search on T1 T2 T3, after the stall sets
cd "$(dirname "$0")"; S=../stall_correction_20261227/results/run.log; until grep -q "finished PIC814$" $S; do sleep 30; done; bash run.sh T1 T2 T3
