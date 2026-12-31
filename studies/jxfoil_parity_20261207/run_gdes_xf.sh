#!/bin/bash
# Runs XFOIL on every line of cases_gdes.txt (tag|section|commands separated by ;) and on the INTE cases; output battery_gdes_xf.txt
cd "$(dirname "$0")"; mkdir -p gdes; : > battery_gdes_xf.txt
while IFS='|' read -r tag sec cmds; do
  [ -z "$tag" ] && continue
  IFS=';' read -r -a arr <<< "$cmds"
  echo "CASE $tag" >> battery_gdes_xf.txt
  ./xfoil_gdes.sh "$sec" "gdes/x_$tag.dat" "${arr[@]}" >> battery_gdes_xf.txt
done < cases_gdes.txt
for c in "inte_a sections/n12jx.dat sections/n66.dat 0.4" "inte_b sections/c9.dat sections/n66.dat 0.7" "inte_c sections/n66.dat sections/c9.dat -0.3"; do
  set -- $c; echo "CASE $1" >> battery_gdes_xf.txt; ./xfoil_gdes.sh INTE $2 $3 $4 gdes/x_$1.dat >> battery_gdes_xf.txt
done
grep -c "^CASE" battery_gdes_xf.txt; ls gdes/x_*.dat | wc -l
