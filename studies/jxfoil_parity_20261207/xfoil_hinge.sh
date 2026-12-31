#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity check of JXfoil's hinge moment (stage 4): FNEW and FMOM after
# one solve. One line: incidence, C_L, hinge point, HMOM, HFX, HFY (XFOIL's six decimals), NOT CONVERGED where VISCAL failed.
#   xfoil_hinge.sh <section file, RELATIVE path> <Re> <Mach> <x_tr upper> <x_tr lower> <alpha> <x hinge> <y hinge | T<y/t>>
#   Re = 0: inviscid. The hinge height as a number, or as T0.5 for XFOIL's relative height y/t (its 999 route).
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
f=$1; re=$2; m=$3; xu=$4; xl=$5; a=$6; xh=$7; yh=$8
case "$yh" in T*) fnew="FNEW $xh 999"; ans="${yh#T}\n";; *) fnew="FNEW $xh $yh"; ans="";; esac
if [ "$re" = 0 ]; then visc=""; else visc="VISC $re\nITER 400\nVPAR\nXTR $xu $xl\n\n"; fi
printf "LOAD $f\n\nPANE\nOPER\n${visc}MACH $m\n$fnew\nALFA $a\nFMOM\n${ans}\nQUIT\n" | timeout 300 "$XF" 2>&1 |
awk -v a="$a" -v inv="$re" '/ a = /{cl=$6} /VISCAL:  Convergence failed/{fail=1} /Flap hinge x,y/{x=$(NF-1); y=$NF}
     /Hinge moment\/span/{sub(/.*= */,""); hm=$1} /x-Force/{sub(/.*= */,""); fx=$1} /y-Force/{sub(/.*= */,""); fy=$1}
     END{ if (hm == "") print "a", a, "no FMOM output"; else printf("a %7.3f  hinge %7.4f %7.4f  HMOM %9.6f  HFX %9.6f  HFY %9.6f %s\n", a, x, y, hm, fx, fy, fail ? "NOT CONVERGED" : "") }'
