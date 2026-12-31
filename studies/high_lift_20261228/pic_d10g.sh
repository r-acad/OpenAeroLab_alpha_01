#!/bin/bash
# control 10 degrees down at zero incidence, the page's mesh: the plain turbulence model (d10s) and the stall correction (d10g)
cd "$(dirname "$0")/../.."; W=$(cygpath -m $PWD); R=$W/validation/high_lift_20261228/results/page_points
timeout 300 julia --startup-file=no --project=TEMP_DELETEABLE/nf1/third_party/JXfoil validation/high_lift_20261228/picture_control_sharp.jl $W/TEMP_DELETEABLE/nf1 $W/validation/high_lift_20261228/pictures/d10_stall_correction.png "NACA 65(2)-415, control 10 degrees down, zero incidence" "$(ls -d $R/d10s/lowspeed/*)" "Standard model" "$(ls -d $R/d10g/lowspeed/*)" "With the stall correction" "Tunnel: lift 0.71. With the correction the flow leaves the control shortly behind the hinge corner, and the lift is close to the measured one."
