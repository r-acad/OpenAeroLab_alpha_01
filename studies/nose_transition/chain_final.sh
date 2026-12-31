#!/bin/bash
# chain_final.sh: the app's own stations (results/app_points.txt: transition, laminar separation or 0.9 chord, whichever is first): Ladson's free transition, then his strips at 5 % (lower side 0.05)
cd "$(dirname "$0")"; F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-45}"; }
r(){ w; bash launch.sh $1 nose_runs.jl $PWD/inputs/sharp.toml $F 0 x $2 "$3" 90; }
l(){ grep "^LIST $1 " results/app_points.txt | cut -d' ' -f3; }
r final_a 5.97e6 "$(l 5.97e6)"; r final_b 3.94e6 "$(l 3.94e6)"; r final_c 8.86e6 "$(l 8.86e6)"; r final_d 2.00e6 "$(l 2.00e6)"
r final_strips 6e6 "0:0.05/0.05,4:0.05/0.05,8:0.023995/0.05,10:0.0118756/0.05,12:0.00783748/0.05,14:0.00630853/0.05,15:0.00588743/0.05"
