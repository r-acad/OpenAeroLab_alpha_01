#!/bin/bash
# run.sh <solver folder> <threads> <name:correction or -:angle> ... : NACA 0012 at Mach 0.15, Re 6e6 on 197,000 cells with the app's flux, one after the other
cd "$(dirname "$0")"; S=$1; TH=$2; shift 2; export OPENBLAS_NUM_THREADS=1 TRANSONIC_RESULTS=$(cygpath -m $PWD/results) JOB_CASE=naca0012 JOB_YPLUS=0.25 JOB_NSTEPS=300,400,3000 LUDWIG_KINETIC_FLUX=lowmach_shear LUDWIG_KINETIC_SHEAR_FLOOR=0.15 LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS=0.3,0.3,0.15
for q in "$@"; do IFS=: read -r N K a <<< "$q"; [ "$K" = - ] && V=off || V=$K
  LUDWIG_SST_SEPARATION=$V JOB_TAG=${N}_a$a JOB_ALPHA=$a julia --startup-file=no --threads=$TH --project=$S/src $S/solvers/transonic/drive_case.jl > logs/${N}_a$a.log 2>&1 & P=$!; sleep 1; echo "$(date '+%F %T') Madrid r7 ${N}_a$a julia MSYS $P Windows $(cat /proc/$P/winpid) threads $TH" >> ../pids.txt; wait $P; echo "${N}_a$a exit $? $(date '+%F %T')" >> done.txt; done; echo "ended $(date '+%F %T')" >> done.txt
