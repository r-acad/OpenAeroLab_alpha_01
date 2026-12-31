#!/bin/bash
# Runs XFOIL's QDES on every case of cases_qdes.txt (xfoil_qdes.sh) -> qdes/x_<tag>.dum, battery_qdes_xf.txt.
# The speed files must exist (battery_qdes.jl prepare).
cd "$(dirname "$0")" || exit 1
grep -v "^#" cases_qdes.txt | while IFS='|' read tag sec alpha mach i1 i2 rule ops; do
  [ -z "$tag" ] && continue
  args=("IQSE $i1 $i2"); IFS=';' read -ra OP <<< "$ops"
  for op in "${OP[@]}"; do
    case "$op" in
      QREA) args+=("QREA qdes/q_$tag.txt");;
      *) args+=("$op");;
    esac
  done
  echo "== $tag"; bash xfoil_qdes.sh $sec $alpha $mach qdes/x_$tag.dum "${args[@]}"
done > battery_qdes_xf.txt
echo "cases: $(grep -c "^== " battery_qdes_xf.txt); failures: $(grep -c -E "NOT WRITTEN|not recognized|missing" battery_qdes_xf.txt)"
