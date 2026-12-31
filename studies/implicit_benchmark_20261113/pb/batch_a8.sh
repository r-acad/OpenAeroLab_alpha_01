#!/bin/bash
# Development batch (13 Nov 2026): alpha 8, level 0 once, then two long fine-level marches from its saved state.
# One GPU job at a time; 100 s pause after each release of the shared GPU lock.
cd "$(dirname "$0")"
wait_job(){ for i in $(seq 1 120); do grep -q "JOB DONE" results/$1/job.log 2>/dev/null && return 0; grep -q "Stacktrace" results/$1/job.err 2>/dev/null && return 1; sleep 8; done; return 2; }
export JOB_ALPHA=8 JOB_ACCEPT=30 JOB_DTT=2.5 JOB_DTC=2.5e-4 JOB_VEVERY=2 JOB_START=kutta JOB_EC=5
export JOB_LEVELS=0 JOB_RRE_Q=0
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_a8_l0 cuda 6; wait_job pb_a8_l0 || exit 1
sleep 100
export JOB_LEVELS=01 JOB_L0_FROM=pb_a8_l0 JOB_NSTEPS1=500 JOB_TOL1=1e-5 JOB_RRE_Q=3 JOB_RRE_EVERY=8
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_a8_l1_rre cuda 6; wait_job pb_a8_l1_rre
sleep 100
export JOB_RRE_Q=0
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_a8_l1_long cuda 6; wait_job pb_a8_l1_long
echo BATCH DONE
