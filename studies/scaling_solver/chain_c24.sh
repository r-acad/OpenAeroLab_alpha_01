#!/bin/bash
# chain_c24.sh: whole runs through the app with the changes of 24 Dec: the picture's two cases, thick edges, the flap sweep (519.7 s before), the flap at 8 degrees, Fine with the flap (2,607 s before)
cd "$(dirname "$0")"; I=$(cygpath -m $PWD/inputs); F=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat"); g="lowspeed_gpu=true"; f="reynolds=3000000 $g gurney_height=0.01 gurney_mode=lower"
bash launch_app.sh c24_nose "$F 14 reynolds=6000000 $g" "$F 14 reynolds=6000000 $g lowspeed_transition=predicted"
bash launch_app.sh c24_base "$I/naca0012_base1.dat 4 reynolds=3000000 $g" "$I/naca0012_base2.dat 4 reynolds=3000000 $g lowspeed_wall_cap_s=900"
bash launch_app.sh c24_flap "4412 0,2,4 $f"
bash launch_app.sh c24_flap8 "4412 8 $f lowspeed_wall_cap_s=1500"
bash launch_app.sh c24_fine "4412 4 $f lowspeed_resolution=fine"
