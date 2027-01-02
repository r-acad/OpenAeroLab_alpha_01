# sphere.jl <output folder> key=value ... : steady flow past a sphere with the processor octree solver, through its own case file
#   from the repository's folder:  julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_sphere_re100/setup/sphere.jl my_results name=s32 cells=32 sizes=4
# cells: in the sphere's diameter; sizes: of cells, each half the one before; front, behind, side: free distance around the sphere in diameters; time: diameters over the stream's speed
using OctreeQ19, Printf; const G = OctreeQ19; const OUT = ARGS[1]
const K = Dict("name" => "sphere", "re" => "100", "cells" => "16", "sizes" => "3", "front" => "4", "behind" => "8", "side" => "4", "time" => "40", "u" => "0.05", "wake" => "2.0"); for a in ARGS[2:end]; k, v = split(a, "="); haskey(K, k) || error("unknown key ", k); K[k] = v; end; num(k) = parse(Float64, K[k])
const V3 = NTuple{3,Float64}; unit(v) = v ./ sqrt(sum(abs2, v))
function sphere(r)                                                      # twenty triangles, each cut in four five times, pushed out to the sphere
    t = (1 + sqrt(5))/2; P = unit.(V3[(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)])
    T = [(P[a], P[b], P[d]) for (a, b, d) in ((1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12), (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7), (8, 2, 9), (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10), (5, 10, 6), (3, 5, 12), (7, 3, 11), (9, 7, 8), (10, 9, 2))]
    for _ in 1:5; T = [q for (a, b, d) in T for (x, y, z) in ((unit((a .+ b) ./ 2), unit((b .+ d) ./ 2), unit((d .+ a) ./ 2)),) for q in ((a, x, z), (b, y, x), (d, z, y), (x, y, z))]; end
    [map(v -> r .* v, q) for q in T]
end
function stl(path, T); open(path, "w") do o; write(o, zeros(UInt8, 80), UInt32(length(T))); for (a, b, c) in T
    u = b .- a; w = c .- a; n = unit((u[2]*w[3] - u[3]*w[2], u[3]*w[1] - u[1]*w[3], u[1]*w[2] - u[2]*w[1])); for v in (n, a, b, c), q in v; write(o, Float32(q)); end; write(o, UInt16(0)); end; end; end
const NL = Int(num("sizes")); const N = Int(num("cells")); const STEPS = ceil(Int, num("time")*N/num("u")/2^(NL - 1)); const EVERY = max(1, STEPS ÷ 400); const CASE = joinpath(OUT, K["name"]); mkpath(CASE); stl(joinpath(CASE, "model.stl"), sphere(.5))
write(joinpath(CASE, "config.yaml"), """
basic:
  stl_file: ["model.stl"]
  stl_scale: 1.0
  alpha: 0.0
  beta: 0.0
  surface_resolution: $N
  num_levels: $NL
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  reference_area_of_full_model: $(pi/4)
  reference_dimension: "x"
  fluid: {density: 1.0, kinematic_viscosity: $(1/num("re")), speed_of_sound: 343.0}
  flow: {velocity: 1.0}
  simulation: {steps: $STEPS, ramp_steps: $(max(10, STEPS ÷ 40)), output_freq: $STEPS, slice_output_freq: $STEPS, build_only: false, output_dir: "RESULTS"}
mesh: {min_dx: 0, num_levels: $NL}
advanced:
  numerics: {lattice: "d3q19", u_lattice: $(num("u"))}
  domain: {upstream: $(num("front")), downstream: $(num("behind")), lateral: $(num("side")), height: $(num("side"))}
  boundary: {transverse_freestream: true}
  forces: {enabled: true, moment_center: [0, 0, 0], output_freq: $EVERY}
  diagnostics: {freq: $(10EVERY)}
  slice: {planes: ["xz_mid"]}
octree_q19:
  precision: f32
  mesh: {levels: $NL, finest_dx_m: $(1/N), band_fine: 8, band: 6, wake: {length: $(num("wake")), level_offset: 1, margin: 0.2}}
  numerics: {hrr_sigma: 0.98, sgs: none, u_lattice: $(num("u"))}
  checkpoint: {every_minutes: 200, keep: 1}
""")
t0 = time(); st = G.run_case(G.load_case(CASE; build_only=false)); L = [split(l, ',') for l in eachline(joinpath(CASE, "RESULTS", "csv", "forces.csv"))]; c(n) = findfirst(==(n), L[1]); R = [parse.(Float64, l[[c("Step"), c("Cd"), c("Cl"), c("Cs")]]) for l in L[2:end]]; E = [r for r in R if r[1] >= .75STEPS]; m(k) = sum(r[k] for r in E)/length(E)
cells = st.mesh.counts["fluid_total"]
open(joinpath(OUT, K["name"]*"_drag.csv"), "w") do o; println(o, "time,drag,lift,side"); for r in R; @printf(o, "%.4f,%.6f,%.6f,%.6f\n", r[1]*num("time")/STEPS, r[2], r[3], r[4]); end; end
open(joinpath(OUT, K["name"]*"_run.csv"), "w") do o; println(o, "name,re,cells_per_diameter,sizes,front,behind,side,cells,steps,drag,lowest,highest,lift,side_force,seconds"); @printf(o, "%s,%g,%d,%d,%g,%g,%g,%d,%d,%.5f,%.5f,%.5f,%.6f,%.6f,%.0f\n", K["name"], num("re"), N, NL, num("front"), num("behind"), num("side"), cells, STEPS, m(2), extrema(r[2] for r in E)..., m(3), m(4), time() - t0); end
# the flow in the middle plane, for the picture
open(joinpath(OUT, K["name"]*"_plane.csv"), "w") do o; println(o, "level,size,x,z,speed,u"); M = st.mesh; lo, _ = (minimum, maximum)
    for (l, Lv) in enumerate(M.levels), q in 1:Lv.nocts, k in 1:8; Lv.kind[k, q] == G.K_FLUID || continue; p = G.slot_centre(Lv, G.slot_id(k, q)); abs(p[2] - (num("side") + .5) - .5Lv.dx) < .51Lv.dx || continue; u = [Float64(st.levels[l].u[k, d, q]) for d in 1:3] ./ num("u"); @printf(o, "%d,%g,%.5f,%.5f,%.5f,%.5f\n", l, Lv.dx, p[1] - num("front") - .5, p[3] - num("side") - .5, sqrt(sum(abs2, u)), u[1]); end; end
@printf("%s: drag %.5f (%.5f to %.5f), %d cells, %.0f s\n", K["name"], m(2), extrema(r[2] for r in E)..., cells, time() - t0)
