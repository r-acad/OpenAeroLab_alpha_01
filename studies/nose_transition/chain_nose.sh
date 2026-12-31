#!/bin/bash
# chain_nose.sh: the polar with the panel solver's transition points (Ncrit 9, strips at 5 %), and at 14 degrees each side alone and an earlier point (Ncrit 4)
cd "$(dirname "$0")"; F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-60}"; }
w 30; bash launch.sh nose_polar nose_runs.jl $PWD/inputs/sharp.toml $F 0 x 6e6 "0:0/0,0:0.05/0.05,4:0/0,4:0.05/0.05,8:0/0,8:0.0235/0.05,10:0/0,10:0.0158/0.05,12:0/0,12:0.0114/0.05" 90
w; bash launch.sh nose_high nose_runs.jl $PWD/inputs/sharp.toml $F 0 x 6e6 "14:0.0093/0,14:0/0.05,14:0.0069/0.05,14:0.004/0.05,13:0/0,13:0.0105/0.05,15:0/0,15:0.0086/0.05" 90
