#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity checks of JXfoil's operating modes (stage 3): fixed lift (CL) and
# the Reynolds/Mach "types" (TYPE 1, 2, 3). One line per point: alpha, C_L, C_m, C_D, transition stations, Newton iterations,
# NOT CONVERGED where VISCAL failed.
#   xfoil_oper.sh <section file, RELATIVE path> <Re> <Mach> <x_tr upper> <x_tr lower> <type> <seq|cold> <A|C> <value> ...
#   A: the values are incidences (ALFA); C: the values are lift coefficients (CL). Re and Mach are XFOIL's VISC and MACH inputs:
#   for type 2 they are Re sqrt(CL) and M sqrt(CL), for type 3 Re CL and M.
#   Re = 0: inviscid (values through a polar file, since the headless build prints no inviscid forces).
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
f=$1; re=$2; m=$3; xu=$4; xl=$5; ty=$6; mode=$7; ac=$8; shift 8
[ "$ac" = C ] && cmd=CL || cmd=ALFA
run() { cmds=""; for a in "$@"; do cmds="${cmds}$cmd $a\n"; done
  if [ "$re" = 0 ]; then
    p=$(mktemp -u xfpol_XXXXXX.txt)
    printf "LOAD $f\n\nPANE\nOPER\nTYPE $ty\nMACH $m\nPACC\n$p\n\n${cmds}PACC\n\nQUIT\n" | timeout 120 "$XF" > /dev/null 2>&1
    awk 'f&&NF>=5{printf("a %7.3f  CL %7.4f  Cm %7.4f  inviscid\n", $1, $2, $5)} /^ *-----/{f=1}' $p; rm -f $p
  else
    printf "LOAD $f\n\nPANE\nOPER\nVISC $re\nMACH $m\nTYPE $ty\nITER 400\nVPAR\nXTR $xu $xl\n\n${cmds}QUIT\n" | timeout 300 "$XF" 2>&1 |
    awk '/ a = /{a=$3; cl=$6} /CD =/{cm=$3; cd=$6} /Side 1 .*transition at/{x1=$(NF-1)} /Side 2 .*transition at/{x2=$(NF-1)} /rms:/{it++}
         /VISCAL:  Convergence failed/{fail=1}
         /\.OPERv/{ if (it > 0) printf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  it %3d %s\n", a, cl, cm, cd, x1, x2, it, fail ? "NOT CONVERGED" : ""); it=0; fail=0 }'
  fi; }
if [ "$mode" = cold ]; then for a in "$@"; do run $a; done; else run "$@"; fi
