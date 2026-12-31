#!/bin/bash
# chain3.sh: the runs of T1 to T3 when the stall correction's runs are done (chain.sh waited for the hydrofoil only)
cd "$(dirname "$0")"; until grep -q "finished A W_2 tmr B nlf C naca E D" ../stall_correction_20261227/results/run.log 2>/dev/null; do sleep 20; done; bash run.sh T1 T2 T3
