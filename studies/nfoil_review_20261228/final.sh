#!/bin/bash
# final.sh: everything again with the final code (default :rfoil, the refused answer kept out): the 24 held-out cases, D3's strips, the seven free polars with the timing
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1; P=../../TEMP_DELETEABLE/nf1/third_party/JXfoil; mkdir -p results/timing2_rfoil results/timing2_xfoil2
echo "$(date '+%F %H:%M:%S') Madrid final.sh (12 x 1 thread) bash $$ windows $(cat /proc/$$/winpid)" >> pids.txt
{ for c in 0012 s814 618 du97 naca4412 nlf0416 s805; do echo "timing2.jl $c rfoil results/timing2_rfoil/$c.txt"; done
  for c in nlf0416 naca4412 s814 s805 618; do for e in xfoil rfoil; do echo "final_trip.jl $c $e results/log_final_trip_${c}_$e.txt"; done; done
  for c in $(grep -v '^section' measured/held_out.csv | grep -oE '^[0-9]{4,5}' | sort -u); do for e in rfoil xfoil; do echo "heldout.jl $c $e results/log_final_held_${c}_$e.txt"; done; done
  for c in s805 nlf0416; do echo "timing2.jl $c xfoil results/timing2_xfoil2/$c.txt"; done; } | xargs -P 14 -L 1 bash -c 'julia --startup-file=no -t 1 --project='$P' $0 $1 $2 > $3 2>&1; echo "final $0 $1 $2 exit $? $(date "+%F %T")" >> results/done.txt'
echo "final ended $(date '+%F %H:%M:%S')" >> results/done.txt
