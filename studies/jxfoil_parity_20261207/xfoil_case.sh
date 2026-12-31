#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity checks of JXfoil: one line per incidence with alpha, C_L, C_m, C_D,
# the transition stations, the number of Newton iterations and whether VISCAL converged (the 7 Dec wrapper xfoil_forced.sh printed
# the last iterate of a failed case as if it were a result).
#   xfoil_case.sh <section file, RELATIVE path> <Re> <Mach> <x_tr upper> <x_tr lower> <mode> <alpha> ...
#   mode: seq  = the incidences in one XFOIL session, each from the previous solution (XFOIL's usual use)
#         cold = each incidence in a session of its own (the boundary layer started from the inviscid flow)
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
f=$1; re=$2; m=$3; xu=$4; xl=$5; mode=$6; shift 6
run() { cmds=""; for a in "$@"; do cmds="${cmds}ALFA $a\n"; done
  printf "LOAD $f\n\nPANE\nOPER\nVISC $re\nMACH $m\nITER 400\nVPAR\nXTR $xu $xl\n\n${cmds}QUIT\n" | timeout 300 "$XF" 2>&1 |
  awk '/ a = /{a=$3; cl=$6} /CD =/{cm=$3; cd=$6} /Side 1 .*transition at/{x1=$(NF-1)} /Side 2 .*transition at/{x2=$(NF-1)} /rms:/{it++}
       /VISCAL:  Convergence failed/{fail=1} /TRCHEK2/{nan++}
       /\.OPERv/{ if (it > 0) printf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  it %3d %s%s\n", a, cl, cm, cd, x1, x2, it, fail ? "NOT CONVERGED" : "", nan ? "  (NaN in the transition check: " nan ")" : ""); it=0; fail=0; nan=0 }'; }
if [ "$mode" = cold ]; then for a in "$@"; do run $a; done; else run "$@"; fi
