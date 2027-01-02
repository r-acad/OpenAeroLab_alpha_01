#!/bin/bash
# faults_s.sh : rule T12. The three faults that review S planted and no check saw, and the unchanged code, against all checks of checks/test_wall.jl, in private copies (one thread)
cd "$(dirname "$0")"; V=$PWD; T=$V/../../TEMP_DELETEABLE; export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; J="nice -n 5 julia --startup-file=no --threads=1 --project=$(cygpath -m $T/tb1/solvers/pbcav_s1030/src/pbcav)"; mkdir -p results/faults; O=results/faults_s.txt; : > $O
echo "$(date '+%F %T') machine clock, faults_s.sh (MSYS $$, 1 thread)" >> pids.txt
for F in none extra_reversed span_slope_reversed mixing_off; do D=$T/tb_faults/$F; rm -rf "$D"; mkdir -p "$D/solvers" "$D/src"; cp -r $T/tb1/solvers/turbulence_box "$D/solvers/"; cp -r $T/tb1/src/octree_q19 "$D/src/"; B=$D/solvers/turbulence_box
  sub() { c=$(grep -cF -- "$2" "$B/$1"); [ "$c" = 1 ] || { echo "$F: pattern found $c times in $1" >> $O; exit 1; }; julia --startup-file=no -e 'f,a,b=ARGS; write(f, replace(read(f,String), a=>b))' "$(cygpath -m $B/$1)" "$2" "$3"; }
  case $F in extra_reversed) sub hbox.jl 'r1 -= ex[s];' 'r1 += ex[s];';; span_slope_reversed) sub patch.jl 'w = isodd(j) ? -T(0.125) : T(0.125)' 'w = isodd(j) ? T(0.125) : -T(0.125)';; mixing_off) sub box.jl 'fl > 0x02 || return zero(T);' 'return zero(T);';; esac
  L=results/faults/s_$F.log; $J "$(cygpath -m $B)/checks/test_wall.jl" > "$L" 2>&1; echo "$F: exit $?, met $(grep -c 'MET$' "$L"), missed: $(grep 'MISSED$' "$L" | cut -d' ' -f1 | tr '\n' ' ')" >> $O; rm -rf "$D"; done; echo "ended $(date '+%F %T')" >> $O
