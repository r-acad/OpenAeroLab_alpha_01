#!/bin/bash
# verify_re.sh: option C's exact curve at the Reynolds numbers of the user's chord, 0.5 m (STUDY_LOG.md, 27 December, 11:39). As verify.sh, but point 1 first; its lift scales JXfoil's change of lift for the others.
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; R=$(cygpath -m "$T/lam1"); export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 TR_WALL=900; n=c25bt
RE=(0 8.18e6 9.57e6 1.027e7 8.89e6 1.027e7 1.043e7); A=(0 0.808 -0.241 -0.267 0.252 -0.321 -0.299); D=(0 0.0294 0.0210 0.0114 0.0252 0.0112 0.0044)
while kill -0 ${1:-0} 2>/dev/null; do sleep 3; done; S=0.8
for p in 1 3 6 2 5 4; do while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done
  a=$(awk -v a=${A[$p]} -v d=${D[$p]} -v s=$S -v re=${RE[$p]} 'BEGIN{m=a-s*d/0.1045; printf "%.4f:%s:0:0.01/0.01,%.4f:%s:0:0.01/0.01,%.4f:%s:0:0.01/0.01",m,re,m-.25,re,m+.25,re}'); echo "p$p scale $S: $a" >> results/${n}_angles.txt
  julia --startup-file=no --project=$R/solvers/pbcav_s1030/src/pbcav ../laminar_transition/tr_runs.jl $R "$(cygpath -m "$T/lam_s")" ../ac75_third_opinion/fine.toml "$(cygpath -m "$V/sections/$n/p$p.dat")" "$(cygpath -m "$V/results/${n}_p$p")" "$a" > results/${n}_p$p.txt 2>&1 & P=$!; sleep 1
  echo "$(date '+%F %T') Madrid tr_runs ${n}_p$p julia MSYS $P Windows $(cat /proc/$P/winpid) threads 4 OPENBLAS 1" >> pids.txt; wait $P; echo "$(date '+%F %T') ${n}_p$p exit $?" >> results/verify.log
  [ $p = 1 ] && S=$(awk '/^CASE alpha/{a[++i]=$3; for(j=1;j<=NF;j++) if($j=="CL") c[i]=$(j+1)} END{s=(c[3]-c[2])/(a[3]-a[2]); d=c[1]+s*(0.808-a[1])-0.499954; r=d/0.0294; if(i<3||r<0.1||r>2) r=0.8; printf "%.3f",r}' results/${n}_p1.txt)
  sleep 45; done; echo "$(date '+%F %T') $n done" >> results/verify.log
