#!/bin/bash
# Transonic validation batch (14 Nov 2026), CPU jobs one at a time.
cd "$(dirname "$0")"
run(){ tag=$1; powershell.exe -NoProfile -ExecutionPolicy Bypass -File launch_transonic.ps1 $tag; for i in $(seq 1 400); do grep -q "JOB DONE" results/$tag/job.log 2>/dev/null && return 0; grep -q "^ERROR" results/$tag/job.err 2>/dev/null && return 1; sleep 6; done; return 2; }
export JOB_CASE=case6 JOB_MESH=regular; run case6_regular_k05
export JOB_CASE=oat15a_2.5 JOB_MESH=app_nested; run oat15a_2.5_app_k05
export JOB_CASE=case9 JOB_MESH=app_nested; run case9_app_k05
export JOB_CASE=oat15a_3.0 JOB_MESH=app_nested; run oat15a_3.0_app_k05
echo CASES BATCH DONE
