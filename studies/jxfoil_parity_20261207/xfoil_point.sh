#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity check of JXfoil's point commands (stage 5c).
#   xfoil_point.sh HALF <section file, RELATIVE path> <output coordinate file, RELATIVE>
#        the top-level HALF command on the loaded points, PCOP (buffer points as the current section), SAVE
#   CADD and LINS are GDES commands: use xfoil_gdes.sh ("CADD <angle> <1|2> <x1> <x2>", "LINS <x/c 1> <factor 1> <x/c 2> <factor 2>";
#        CADD with XFOIL's defaults: the arguments "CADD" "" "" "", three blank lines for its three questions).
# Prints the number of points saved.
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
[ "$1" = HALF ] || { echo "usage: xfoil_point.sh HALF <section> <output>"; exit 1; }
out=$3; rm -f "$out"
printf "LOAD $2\n\nHALF\nPCOP\nSAVE $out\n\nQUIT\n" | timeout 120 "$XF" > /dev/null 2>&1
[ -s "$out" ] && echo "$out: $(( $(wc -l < "$out") - 1 )) points" || echo "$out: NOT WRITTEN"
