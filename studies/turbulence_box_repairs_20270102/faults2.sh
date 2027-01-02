#!/bin/bash
# faults.sh <fault ...>: rule T5. Puts one fault at a time into a copy of tb1 (TEMP_DELETEABLE/tb_faults/<fault>) and runs the parts of tools/tests/turbulence_box.jl that could see it, one Julia process with one thread. "none": no fault. The seven of review P and three more (friction of the channel program, pressure in the friction law, a stored mean). Copy of faults.sh with viscosity_half added.
ROOT=<workspace>; T=$ROOT/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE; V=$ROOT/02_PRIVATE_PROJECT_DEVELOPMENT/validation/turbulence_box_repairs_20270102
export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; J="nice -n 10 julia --startup-file=no --threads=1 --project=$(cygpath -m $T/tb1/solvers/pbcav_s1030/src/pbcav)"; mkdir -p $V/results/faults
echo "$(date '+%F %T') Madrid faults2.sh $* (MSYS $$, 1 thread)" >> $V/pids.txt
for F in "$@"; do D=$T/tb_faults/$F; rm -rf "$D"; mkdir -p "$D/solvers" "$D/src"; cp -r $T/tb1/solvers/turbulence_box "$D/solvers/"; cp -r $T/tb1/src/octree_q19 "$D/src/"; B=$D/solvers/turbulence_box
  sub() { c=$(grep -cF -- "$2" "$B/$1"); [ "$c" = 1 ] || { echo "$F: pattern found $c times in $1"; exit 1; }; julia --startup-file=no -e 'f,a,b=ARGS; write(f, replace(read(f,String), a=>b))' "$(cygpath -m $B/$1)" "$2" "$3"; }
  case $F in
    none) ;;
    viscosity_half) sub hbox.jl "tau = T(3)*(p.nu + so[2, i] + subgrid" "tau = T(3)*(T(.5)*p.nu + so[2, i] + subgrid";;
    friction_doubled) sub hbox.jl 'r1 = -ut*ut*w1/U; r2 = -ut*ut*w2/U; if ex' 'r1 = -T(2)*ut*ut*w1/U; r2 = -T(2)*ut*ut*w2/U; if ex';;
    friction_reversed) sub hbox.jl 'r1 = -ut*ut*w1/U; r2 = -ut*ut*w2/U; if ex' 'r1 = ut*ut*w1/U; r2 = ut*ut*w2/U; if ex';;
    eddies_shear_reversed) sub inflow.jl 'c = -t[k]/a' 'c = t[k]/a';;
    fourth_moment_reversed) sub box.jl 'r = rho*E(1/24)' 'r = -rho*E(1/24)';;
    vbox_friction_reversed) sub vbox.jl 'r1 = -tw*w1/U; r2 = -tw*w2/U' 'r1 = tw*w1/U; r2 = tw*w2/U';;
    law_pressure_reversed) sub law.jl 'P = slope(blur' 'P = -slope(blur';;
    patch_stress_twice) sub patch.jl 'z = 1/of/(2/oc)/(1 - oc)' 'z = 1/of/(1/oc)/(1 - oc)';;
    mean_shear_wrong) sub hbox.jl 's_8 += u*w;' 's_8 += u*v;';;
    inflow_wave_reversed) sub hbox.jl 'ux -= p.soft' 'ux += p.soft';;
    *) echo "unknown fault $F"; continue;;
  esac
  cd "$D"; L=$V/results/faults/$F.log; $J "$(cygpath -m $B)/checks/test_wall.jl" > "$L" 2>&1; for p in uniform shear; do $J "$(cygpath -m $B)/checks/test_patch.jl" $p >> "$L" 2>&1; done; BOX_ISO=0 $J "$(cygpath -m $B)/checks/test_box.jl" collision >> "$L" 2>&1
  echo "$(date +%T) $F: met $(grep -c 'MET$' "$L"), missed: $(grep 'MISSED$' "$L" | cut -d' ' -f1 | tr '\n' ' ')$(grep -c '^ERROR' "$L") errors; collision: $(grep -c 'all pass' "$L")"
done
