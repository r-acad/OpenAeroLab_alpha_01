#!/bin/bash
# chain_x.sh: set X after the test set's P and Q
cd "$(dirname "$0")"; until grep -q "finished P Q$" ../stall_test_set_20261227/results/run.log 2>/dev/null; do sleep 20; done; bash run2.sh X
