#!/bin/bash
# chain_pic.sh: flow pictures of the S814 at 12 degrees (standard and published correction) after the last set of the test set
cd "$(dirname "$0")"; until grep -q "finished Y$" results/run.log && grep -q "finished X$" results/run.log; do sleep 30; done; bash pic_run.sh s814 12 1.5e6 predicted; echo "$(date '+%F %T') finished PIC814" >> results/run.log
