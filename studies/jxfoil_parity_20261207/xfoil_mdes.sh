#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity check of JXfoil's full-inverse design (stage 6, MDES).
#   xfoil_mdes.sh <section file, RELATIVE path> <alpha, deg> <output coordinate file> <output coefficient file> ["<MDES command>" ...]
# Loads the section (its own points, no repanelling), solves at the incidence if it is not 0 (OPER, ALFA), enters MDES, sends
# the commands one per line (TGAP dx dy | TANG deg 0 | FILT | SYMM | AQ deg | CQ cl | EXEC | PERT then "n dre dim" | READ then
# a speed file), dumps the mapping coefficients (DUMP), leaves MDES, copies the buffer points to the current section (PCOP) and
# saves it. Prints XFOIL's lines on the trailing edge, the mapping passes, the operating point and the Qspec lift and moment.
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
f=$1; a=$2; out=$3; cn=$4; shift 4; rm -f "$out" "$cn"
pre=""; [ "$a" != 0 ] && pre="OPER\nALFA $a\n\n"
cmds=""; for c in "$@"; do cmds="$cmds$c\n"; done
printf "LOAD $f\n\n${pre}MDES\n${cmds}DUMP $cn\n\nPCOP\nSAVE $out\n\nQUIT\n" | timeout 180 "$XF" 2>&1 |
  grep -a "Current TE gap\|max(dw)\|alpha =\|converged\|not recognized\|error\|did not" | tr -s ' ' | grep -a -n "" | awk -F: '/max\(dw\)/{n++; last=$0; next} {if(n){print " mapping passes: " n; n=0} sub(/^[0-9]+:/,""); print}'
[ -s "$out" ] && echo " $out: $(( $(wc -l < "$out") - 1 )) points" || echo " $out: NOT WRITTEN"
