#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity check of JXfoil's geometry tools (stage 5): one or more GDES
# commands on a loaded section, the result written with SAVE, the lines XFOIL prints kept.
#   xfoil_gdes.sh <section file, RELATIVE path> <output coordinate file, RELATIVE> "<GDES command>" ["<GDES command>" ...]
#   xfoil_gdes.sh INTE <file 0> <file 1> <fraction> <output coordinate file>
# Prints XFOIL's lines for thickness, camber, radius, corner angle and the BEND table; the coordinates go to the output file
# (XFOIL's G15.7). The section is not repanelled: the buffer airfoil is the loaded file's points.
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
if [ "$1" = INTE ]; then
  out=$5; rm -f "$out"
  printf "INTE\nF\n$2\nF\n$3\n$4\nblend\nPCOP\nSAVE $out\n\nQUIT\n" | timeout 120 "$XF" 2>&1 | grep -a "airfoil \"\|Result has been" | tr -s ' '
  exit 0
fi
f=$1; out=$2; shift 2; rm -f "$out"
cmds=""; for c in "$@"; do cmds="$cmds$c\n"; done
printf "LOAD $f\n\nGDES\n${cmds}X\n\nSAVE $out\n\nQUIT\n" | timeout 120 "$XF" 2>&1 |
  grep -a "Max thickness\|Max camber\|New LE radius\|Maximum panel corner\|Rotating buffer\|Current gap\|=.*[0-9]E[-+][0-9]\|Area =\|Slen =\|Xc =\|Yc =\|Iyy\|Ixx\|J  \|J/t\|not recognized\|Questionable" | tr -s ' '
