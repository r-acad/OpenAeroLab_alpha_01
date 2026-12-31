#!/bin/bash
# wait_step1.sh: once the 17 sweeps and the repeat of s805_griffin have ended, the 63(3)-618 with a1' = 0.29 again in steps of one degree from 6 (it had stopped at 6: no start at 8, and 10 is too far from 6). Its first files and log are kept in results/m2900_618_first
cd "$(dirname "$0")"
until tail -1 results/sweeps/done.txt | grep -q "^ended: s805_griffin"; do sleep 20; done
mkdir -p results/m2900_618_first; cp results/runs_m/618_m2900_* results/sweeps/618_m2900.log results/m2900_618_first/
exec bash run_m.sh 618_m2900_step1
