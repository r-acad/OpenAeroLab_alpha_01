#!/bin/bash
# chain.sh: the plain and published candidates on the four new sections, when set G of the correction study is done
cd "$(dirname "$0")"; until grep -q "finished G$" ../stall_correction_20261227/results/run.log; do sleep 20; done; bash run.sh P Q
