#!/bin/bash
# six_prof.sh <repo> <tag>: the start of six.sh's run (flows at the start, derivatives) under the profiler
sed 's#\$r/solvers/hydrofoil/design.jl \$t#'"$(cygpath -m "$(cd "$(dirname "$0")" && pwd)")"'/grad_prof.jl $r $t#' "$(dirname "$0")/six.sh" > "$(dirname "$0")/six_prof_run.sh"; bash "$(dirname "$0")/six_prof_run.sh" "$1" "$2" rmin=0.004484 box=1 iters=0 resume=ac75f_r1:42 csfrom=ac75f_r1:42 clw=100 cpgroup=1 gw=100 soctrim=1 boxmax=2 flap=0.75:0.09:8 sflap=1e-2 lsolve=direct
