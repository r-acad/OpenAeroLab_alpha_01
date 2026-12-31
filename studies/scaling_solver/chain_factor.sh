#!/bin/bash
# chain_factor.sh: whole runs with the SIMPLEC factor of the rule 1 - au = 0.03 sqrt(175104/cells) and around it, on four cases
cd "$(dirname "$0")"; I=$PWD/inputs; N=$(cygpath -m "$PWD/../nose_transition/inputs/sharp.toml"); F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-90}"; }
w; bash launch.sh factor_0 factor_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 0 4 "au=0.95,au=0.9,au=0.94,au=0.97" 100
w; bash launch.sh factor_sharp factor_runs.jl $N $F 0 4 "au=0.95,au=0.954,au=0.97,au=0.98" 150
w; RE=6e6 bash launch.sh factor_sharp14 factor_runs.jl $N $F 0 14 "au=0.95,au=0.954,au=0.97,au=0.98" 200
w; bash launch.sh factor_flap10 factor_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 1 10 "au=0.95,au=0.97" 200
