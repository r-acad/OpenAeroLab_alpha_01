#!/bin/bash
# XFOIL (the headless build of the private tree) for the parity check of JXfoil's NACA 5-digit sections and repanelling (stage 5b).
#   xfoil_pane.sh NACA <designation> <output coordinate file, RELATIVE>
#   xfoil_pane.sh PANE <section file, RELATIVE path> <output coordinate file, RELATIVE> ["<PPAR command>" ...]
#        PPAR commands: "N 200" (points), "P 0.5" (bunching), "T 0.3" (TE/LE spacing ratio), "R 0.4" (refined-area ratio),
#        "XT 0.3 0.6", "XB 0.3 0.6" (refinement limits, upper and lower surface). None: the PANE command with XFOIL's defaults.
# The coordinates go to the output file (XFOIL's G15.7); prints the number of points saved.
XF="$(dirname "$0")/../../Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe"
if [ "$1" = NACA ]; then
  out=$3; rm -f "$out"
  printf "NACA $2\nSAVE $out\n\nQUIT\n" | timeout 120 "$XF" > /dev/null 2>&1
else
  f=$2; out=$3; shift 3; rm -f "$out"
  if [ $# -eq 0 ]; then cmds="PANE\n"; else cmds="PPAR\n"; for c in "$@"; do cmds="$cmds$c\n"; done; cmds="$cmds\n\n"; fi   # a first blank line repanels, a second leaves the menu
  printf "LOAD $f\n\n${cmds}SAVE $out\n\nQUIT\n" | timeout 120 "$XF" > /dev/null 2>&1
fi
[ -s "$out" ] && echo "$out: $(( $(wc -l < "$out") - 1 )) points" || echo "$out: NOT WRITTEN"
