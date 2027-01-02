#!/bin/bash
# queue.sh : the family, then its band, one at a time, 8 threads; waits until the panel scan's workers have ended
cd "$(dirname "$0")"; echo "$(date '+%F %T') Madrid queue.sh MSYS $$ waits for the panel scan" >> pids.txt
for m in $(grep "scan2.jl worker" ../panel_false_answers_20270102/pids.txt | tail -12 | sed 's/.*MSYS \([0-9]*\) .*/\1/'); do while [ -d /proc/$m ]; do sleep 5; done; done
bash run.sh family 8
for a in "band_sa JOB_TURB=sa" "band_a+ JOB_ALPHA=2.89" "band_a- JOB_ALPHA=2.69" "band_m JOB_MACH=0.730"; do set -- $a; bash run.sh $1 8 JOB_LEVELS=4,2 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.15,0.15 $2; done
echo "$(date '+%F %T') Madrid queue ended" >> pids.txt
