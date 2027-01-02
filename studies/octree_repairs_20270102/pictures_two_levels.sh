#!/bin/bash
# Rule S13f, second half: a sphere on two levels, 30 steps, pictures of steps 10, 20 and 30: byte for byte the same on both trees.
# usage: pictures_two_levels.sh <new tree> <tree before>
cd "$(dirname "$0")"; W=$(pwd -W)/../../TEMP_DELETEABLE; S=$W/oq5_scratch/pictures; rm -rf "$S"; export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=-1
for t in new before; do mkdir -p "$S/$t"; cat > "$S/$t/config.yaml" <<YAML
basic:
  stl_file: [model.stl]
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  reference_area_of_full_model: 2.0
  fluid: {density: 1.25, kinematic_viscosity: 0.001}
  flow: {velocity: 10.0}
  simulation: {steps: 30, slice_output_freq: 10}
advanced:
  domain: {upstream: 1.0, downstream: 1.5, lateral: 1.0, height: 1.0}
  slice: {planes: []}
octree_q19:
  precision: f32
  mesh: {levels: 2, finest_dx_m: 0.125, band_fine: 3, band: 3, wake: {length: 0.0}}
  outputs: {surface_vtk: true}
YAML
done
cat > "$S/stl.jl" <<'JL'
point(i, j) = (t = pi * i / 8; f = 2pi * (j % 16) / 16; 0.5 .* (sin(t) * cos(f), sin(t) * sin(f), cos(t)))
for d in ARGS; open(joinpath(d, "model.stl"), "w") do io
    println(io, "solid s"); facet(a, b, c) = (println(io, "facet normal 0 0 0\nouter loop"); foreach(v -> println(io, "vertex ", join(v, " ")), (a, b, c)); println(io, "endloop\nendfacet"))
    for i in 0:7, j in 0:15; a, b, c, e = point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1); i < 7 && facet(a, b, c); i > 0 && facet(a, c, e); end
    println(io, "endsolid s"); end; end
JL
julia --startup-file=no "$S/stl.jl" "$S/new" "$S/before"
for x in "new $1" "before $2"; do set -- "$1" "$2" $x; nice -n 5 julia --startup-file=no -t 1 --project=$W/$4/src/octree_q19 $W/$4/src/octree_q19/main.jl --case "$S/$3" > "$S/$3.log" 2>&1; echo "$3: exit $?, $(tail -1 "$S/$3.log")"; done
n=0; bad=0; for f in "$S"/new/RESULTS/VTK/surface_0000*.{lbmw,lbmp,vtu,vtp}; do [ -f "$f" ] || continue; n=$((n+1)); cmp -s "$f" "$S/before/RESULTS/VTK/$(basename "$f")" || { bad=$((bad+1)); echo "differs: $(basename "$f")"; }; done
echo "$n pictures compared, $bad differ"
