#!/bin/bash
# run_more.sh : case H2 (PLAN.md, addition of 1 January) after run_all.sh has ended, then the low-speed validation runs wanted in _records/2027-01-01_validation_folder/BUILT_low_speed.md; the lock is taken and given back by each run
cd "$(dirname "$0")"; T=$PWD/../../TEMP_DELETEABLE; export OPENBLAS_NUM_THREADS=1 AIRFOIL_GPU_LOCK_MAX_WAIT=14400; R=$(cygpath -m "$T/mf1"); S=$(cygpath -m "$PWD/sections"); B=$PWD/../../memory/project_docs/_records/2027-01-01_validation_folder/build/runs_low_speed
echo "$(date '+%F %T') Madrid run_more.sh bash MSYS $$ Windows $(cat /proc/$$/winpid), waits for run_all.sh" >> pids.txt
until grep -q "^ended: run_all" results/done.txt; do sleep 30; done
n=H2; julia --startup-file=no --threads=4 --project=$R/solvers/pbcav_s1030/src/pbcav run_family.jl $R "$(cygpath -m "$T/lam_s")" "$S/p2.dat" $n -0.345 9.567e6 0 0.01/0.01 s,c,m,f > results/$n.log 2>&1 < /dev/null & p=$!; sleep 1
echo "$(date '+%F %T') Madrid run_family.jl $n (mf1) julia MSYS $p Windows $(cat /proc/$p/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $p; echo "$n exit $? $(date '+%F %T')" >> results/done.txt
bash $B/run.sh n12_tmr_fine n4412_cw_standard n4412_cw_fine n12_npl_standard n12_npl_fine nlf0416_re1m_standard nlf0416_re1m_fine gaw1_fine n65415_fine >> $B/queue.log 2>&1; echo "low-speed list 1 ended $(date '+%F %T')" >> results/done.txt
bash $B/run.sh n4412_fine s814_fine s805_fine n633618_fine nlf0416_fine n0009_re3m n0009_re6m n12_re2m_grit n12_re4m_grit >> $B/queue.log 2>&1; echo "low-speed list 2 ended $(date '+%F %T')" >> results/done.txt
