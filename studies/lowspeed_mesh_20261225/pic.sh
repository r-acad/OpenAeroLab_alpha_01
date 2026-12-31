#!/bin/bash
# pic.sh: the before/after picture from the two app runs of pic_runs.sh
cd "$(dirname "$0")"; T=$(cygpath -m "$(realpath ../../TEMP_DELETEABLE)")
julia --startup-file=no --project=$T/ui1/third_party/JXfoil picture_mesh.jl $T/ui1 nose_before_after.png $T/mesh_pic_old $T/mesh_pic_new flow/surface_2412_a8.0_old_L1.csv flow/surface_2412_a8.0_new_L1.csv flow/surface_2412_a8.0_direct_L2.csv "The nose of NACA 2412 on the low-speed mesh, before and now" "8 degrees, Reynolds number 3 million, turbulent from the nose, Standard mesh, 175,104 cells.\nReference: a mesh made in one piece with 700,416 cells."
