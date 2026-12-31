#!/bin/bash
# Timed runs of 13 Nov 2026 (evening), one at a time with nothing else running:
#   1. the density-based cold job through the PUBLIC functions (CPU, 16 threads), to compare with prototype run 3;
#   2-4. the pressure-based cold job at alpha 4, 8 and 12 deg (GPU), default settings, 100 s after each lock release.
cd "$(dirname "$0")"
until grep -q "BATCH DONE" pb/results/batch_a8.log; do sleep 10; done
sleep 100
powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_cold_public.ps1 public_n2412_a4_run1
for i in $(seq 1 90); do grep -q "job total\|JOB\|Stacktrace\|ERROR" results/public_n2412_a4_run1/job.log results/public_n2412_a4_run1/job.err 2>/dev/null && [ -f results/public_n2412_a4_run1/summary.toml ] && break; sleep 8; done
sleep 20
cd pb
wait_job(){ for i in $(seq 1 120); do grep -q "JOB DONE" results/$1/job.log 2>/dev/null && return 0; grep -q "Stacktrace" results/$1/job.err 2>/dev/null && return 1; sleep 8; done; return 2; }
unset JOB_LEVELS JOB_L0_FROM JOB_NSTEPS1 JOB_TOL1 JOB_RRE_Q JOB_RRE_EVERY JOB_ACCEPT JOB_DTT JOB_DTC JOB_VEVERY JOB_START JOB_EC JOB_ARP JOB_ARCAP
for a in 4 8 12; do
    export JOB_ALPHA=$a
    powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_pb.ps1 pb_final_a$a cuda 6; wait_job pb_final_a$a
    sleep 100
done
echo FINAL BATCH DONE
