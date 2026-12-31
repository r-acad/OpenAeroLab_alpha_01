#!/bin/bash
# the page's two cases with a control turned down, final form of the transition option (tb4, 1901afc): both settle by themselves
cd "$(dirname "$0")/../.."; W=$(cygpath -m $PWD); R=$W/validation/high_lift_20261228/results/page_points
timeout 300 julia --startup-file=no --project=TEMP_DELETEABLE/nf1/third_party/JXfoil validation/high_lift_20261228/picture_control.jl $W/TEMP_DELETEABLE/nf1 $W/validation/high_lift_20261228/pictures/ce_flow.png "NACA 2412 with its control turned down, 4 degrees incidence" "$R/c10e/lowspeed/001_alpha_+4.000" "Control 10 degrees down" "$R/c20e/lowspeed/001_alpha_+4.000" "Control 20 degrees down" "Both cases now settle by themselves in the app, with the position of transition calculated."
