#!/bin/bash
# Cold-job timing, 3 Dec 2026 (TIMING_20261203.md): alpha 4, 8, 12 in turn through drive_cold_public.jl, 16 threads, the clock
# started before Julia starts. Process ids: timing_20261203.pid (this script), results/<tag>/pid.txt (each julia).
cd "$(dirname "$0")"
echo $$ > timing_20261203.pid
export CUDA_VISIBLE_DEVICES=-1
proj="$(cd ../../../01_PUBLIC_PROJECT_REPOSITORY/src && pwd)"
for a in 4 8 12; do
  tag="pub_n2412_a${a}_20261203"; mkdir -p "results/$tag"
  export JOB_TAG="$tag" JOB_ALPHA="$a" JOB_START_EPOCH="$(date +%s.%N)"
  julia --startup-file=no --threads=16 --project="$proj" drive_cold_public.jl > "results/$tag/job.log" 2> "results/$tag/job.err" &
  echo $! > "results/$tag/pid.txt"; wait $!
  echo "$tag: $(grep '^JOB DONE' results/$tag/job.log | cut -c1-200)"
done
echo DONE
