#!/bin/bash
# XFOIL's mixed-inverse design (QDES) for the parity check of JXfoil's stage 7, through the test harness build
# (qdes/harness/build_harness.sh: XFOIL with three keyboard commands added to the QDES menu, the solver untouched).
#   xfoil_qdes.sh <section file, RELATIVE path> <alpha, deg> <Mach> <output dump> ["<QDES command>" ...]
# Loads the section (its own points), sets the Mach number and solves at the incidence (OPER), enters QDES, sends the commands
# one per line (IQSE i1 i2 | QREA file | SMOO | SLOP | CPXX | EXEC n | REST | QSET | QDUM file), dumps the state (QDUM) and quits.
# Prints XFOIL's iteration lines, its lift lines and its messages.
XF="$(dirname "$0")/../../TEMP_DELETEABLE/jxfoil_parity/qdes_build/xfoil_qdes.exe"
[ -x "$XF" ] || { echo "harness build missing: bash qdes/harness/build_harness.sh"; exit 1; }
f=$1; a=$2; m=$3; out=$4; shift 4; rm -f "$out"
pre="OPER\n"; [ "$m" != 0 ] && pre="${pre}MACH $m\n"; pre="${pre}ALFA $a\n\n"
cmds=""; for c in "$@"; do cmds="$cmds$c\n"; done
printf "LOAD $f\n\n${pre}QDES\n${cmds}QDUM $out\n\nQUIT\n" | timeout 180 "$XF" 2>&1 |
  grep -a "dNmax\|dQf\|Qspec:\|Q    :\|New current airfoil\|Not quite\|cannot include\|Must mark\|not recognized\|too short\|Target segment\|CPxx\|tangent" | tr -s ' '
[ -s "$out" ] && echo " $out: $(( $(wc -l < "$out") - 1 )) points" || echo " $out: NOT WRITTEN"
