#!/bin/bash
# Development batch (14 Nov 2026): (i) alpha 12 fine level from the saved coarse state with the safeguarded extrapolation;
# (ii) alpha 4 coarse level with convective ratio 20 and per-cell relaxation 0.15. One GPU job at a time, 100 s apart.
cd "$(dirname "$0")"
wait_job(){ for i in $(seq 1 150); do grep -q "JOB DONE" results/$1/job.log 2>/dev/null && return 0; grep -q "Stacktrace" results/$1/job.err 2>/dev/null && return 1; sleep 8; done; return 2; }
export JOB_ALPHA=12 JOB_L0_FROM=pb_final_a12 JOB_NSTEPS1=700 JOB_TOL1=1e-4
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_a12_l1_safe cuda 6; wait_job pb_a12_l1_safe
sleep 100
unset JOB_L0_FROM JOB_NSTEPS1 JOB_TOL1
export JOB_ALPHA=4 JOB_LEVELS=0 JOB_EC=20 JOB_KC=0.15
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_l0_ec20_kc cuda 6; wait_job pb_l0_ec20_kc
echo BATCH B DONE
