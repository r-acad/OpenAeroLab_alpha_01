#!/bin/bash
# Runs XFOIL's MDES on every case of cases_mdes.txt (xfoil_mdes.sh) -> mdes/x_<tag>.dat, mdes/x_<tag>.cn, battery_mdes_xf.txt.
# The speed files of the READ cases must exist (battery_mdes.jl prepare).
cd "$(dirname "$0")" || exit 1
grep -v "^#" cases_mdes.txt | while IFS='|' read tag sec alpha ops; do
  [ -z "$tag" ] && continue
  args=(); IFS=';' read -ra OP <<< "$ops"
  for op in "${OP[@]}"; do
    case "$op" in
      PERT*) args+=("PERT" "${op#PERT }");;
      READ*) args+=("READ" "mdes/q_$tag.txt");;
      *) args+=("$op");;
    esac
  done
  echo "== $tag"; bash xfoil_mdes.sh $sec $alpha mdes/x_$tag.dat mdes/x_$tag.cn "${args[@]}"
done > battery_mdes_xf.txt
echo "cases: $(grep -c "^== " battery_mdes_xf.txt); failures: $(grep -c -E "NOT WRITTEN|not recognized|error" battery_mdes_xf.txt)"
