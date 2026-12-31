#!/bin/bash
# chain_coarse.sh: whole Standard runs with the correction, the laminar-nose runs, then ten steps on Fine from the stored late state; each waits for the GPU lock
cd "$(dirname "$0")"; T=$(cygpath -m "$PWD/../../TEMP_DELETEABLE/scaling"); I=$PWD/inputs; F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-20}"; }
w; bash launch.sh coarse_1 coarse_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 1 4 "its=3,its=2,its=3;au=0.97" 200
w; bash ../nose_transition/launch.sh nose_14 nose_runs.jl $I/sharp_a4.toml $F 0 14 6e6 "0/0,0.0093/0.05,0.05/0.05,0.02/0.05" 200
w; FROM=$T/flap_level2_step125.jls STEPS=8 bash launch.sh coarse_2 coarse_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 2 4 "au=0.95,its=3,its=5,au=0.97" 200
