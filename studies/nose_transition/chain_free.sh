#!/bin/bash
# chain_free.sh: the tunnel's twelve free-transition points (Ladson, Table I), turbulent everywhere and with the panel solver's points (results/free_*.txt, Ncrit 9)
cd "$(dirname "$0")"; F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-60}"; }
r(){ w; bash launch.sh flow_$1 nose_runs.jl $PWD/inputs/sharp.toml $F 0 x $1 "$2" 90; }
r 5.97e6 "0.05:0/0,0.05:0.407/0.417,10.18:0/0,10.18:0.0152/1,15.2:0/0,15.2:0.0086/1"
r 3.94e6 "-0.04:0/0,-0.04:0.477/0.469,10.02:0/0,10.02:0.0167/1,15.14:0/0,15.14:0.0094/1"
r 8.86e6 "-0.1:0/0,-0.1:0.367/0.351,10.3:0/0,10.3:0.0136/1,15.12:0/0,15.12:0.0079/1"
r 2.00e6 "0:0/0,0:0.576/0.576,10.15:0/0,10.15:0.0199/1,15.25:0/0,15.25:0.0112/1"
