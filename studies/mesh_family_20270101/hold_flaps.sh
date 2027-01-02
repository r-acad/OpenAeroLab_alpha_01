#!/bin/bash
# hold_flaps.sh : lets the 12 degree angle of the three-gap sweep end, stops that sweep (only the processes recorded for it), frees the lock it held, then starts the mesh runs
cd "$(dirname "$0")"; H=../high_lift_20261228; L=$H/results/hybrid/me_boeing_c44_sst.log; D=../../TEMP_DELETEABLE/GPU_LOCK.d; echo "$(date '+%F %T') Madrid hold_flaps.sh bash MSYS $$ Windows $(cat /proc/$$/winpid)" >> pids.txt
b=$(grep "run_boeing.sh bash" $H/pids.txt | tail -n 1 | sed -E 's/.*Windows ([0-9]+).*/\1/'); j=$(grep "run_el.jl boeing_c44_sst" $H/pids.txt | tail -n 1 | sed -E 's/.*Windows ([0-9]+).*/\1/'); echo "sweep: bash $b, julia $j"
until grep -qE "^CASE boeing_c44_sst alpha  12.00" $L; do sleep 5; done; for i in $(seq 1 24); do ls $H/../../TEMP_DELETEABLE/hl_meshes/boeing_c44_sst_+12.00.flow >/dev/null 2>&1 && break; sleep 5; done; sleep 10
grep "^CASE" $L | tail -n 1 | cut -c1-170; taskkill //PID $b //F; taskkill //PID $j //F; sleep 5
if ! tasklist //FI "PID eq $j" | grep -q julia && grep -q "$j" $D/owner.txt 2>/dev/null; then cat $D/owner.txt; rm $D/owner.txt && rmdir $D && echo "lock of the stopped sweep removed"; fi
echo "$(date '+%F %T') Madrid sweep boeing_c44_sst stopped after 12 degrees by hold_flaps.sh (bash $b, julia $j): mesh checks first" >> $H/pids.txt
exec bash run_all.sh
