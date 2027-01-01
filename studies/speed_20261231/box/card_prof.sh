#!/bin/bash
# card_prof.sh <code dir>...: prof.jl of each on the card, one after another, under the shared lock (about a minute each)
cd "$(dirname "$0")"; T=$PWD/../../../TEMP_DELETEABLE; L=$T/GPU_LOCK.d; E=$(cygpath -m $T/mg1/solvers/pbcav_s1030/src/pbcav); export OPENBLAS_NUM_THREADS=1; mkdir -p results
echo "$(date '+%F %T') card_prof.sh $* bash $$ windows $(cat /proc/$$/winpid)" >> ../pids.txt
until mkdir "$L" 2>/dev/null; do sleep 10; done; echo "speed study, box profile (speed_20261231/box/card_prof.sh, bash $$); started $(date -u +%FT%TZ)" > "$L/owner.txt"; echo "lock $(date '+%F %T')"
for c in "$@"; do timeout 400 julia --startup-file=no --threads=2 --project=$E $c/prof.jl prof_$(basename $c) device=cuda m=300 span=0.2 units=40 slim=0.02 soft=1 law=1 fine=0.35:1.25:0.2,0.55:0.9:0.16 > results/prof_$(basename $c).out 2>&1 < /dev/null; echo "$c exit $? $(date '+%F %T')"; done
rm -f "$L/owner.txt"; rmdir "$L"; echo "released $(date '+%F %T')"
