#!/bin/bash
# finish_c24.sh: installs the review's solver corrections (edit_c24b.jl) in the public tree once no app job uses it, checks that the solver equals the tested copy, renews the manifest,
# then runs the test set (three lanes) and a short GPU confirmation at the same time (threads 6 + 4 + 4 + 10)
cd "$(dirname "$0")"; R=$(cygpath -m "$PWD/../../../01_PUBLIC_PROJECT_REPOSITORY"); C=$(cygpath -m "$PWD/../../TEMP_DELETEABLE/cand24")
grep -q "PB_SST_LAMINAR is read only by" "$R/solvers/pbcav_s1030/src/pbcav/knobs.jl" || julia --startup-file=no edit_c24b.jl "$R" || exit 1
for f in solvers/pbcav_s1030 ; do diff -r "$C/$f" "$R/$f" > results/install_diff.txt || { echo "the installed solver differs from the tested copy"; head results/install_diff.txt; exit 1; }; done
cmp "$C/tools/tests/pbcav_steady_march.jl" "$R/tools/tests/pbcav_steady_march.jl" || exit 1
julia --startup-file=no manifest_c24.jl "$R" || exit 1
F="$R/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat"; rm -f results/tests_c24b/summary.txt
bash test_set.sh tests_c24b a 6 & bash test_set.sh tests_c24b b 4 & bash test_set.sh tests_c24b c 4 &
bash launch_app.sh c24b_confirm "$F 14 reynolds=6000000 lowspeed_gpu=true" "$F 14 reynolds=6000000 lowspeed_gpu=true lowspeed_transition=predicted" "$F 10,12,14 reynolds=6000000 lowspeed_gpu=true lowspeed_transition=predicted" &
wait; cat results/tests_c24b/summary.txt; grep "^  alpha\|completed after" results/app_c24b_confirm.txt
