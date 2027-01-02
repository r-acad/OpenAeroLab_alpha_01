# Rules S9a to S9c: loads on a mesh whose body stands in the coarsest cells. usage: julia --project=<tree>/src/octree_q19 s9.jl a|b|c <scratch folder> [<name>]
using OctreeQ19, Printf
const G = OctreeQ19
const TREE = dirname(dirname(dirname(pathof(OctreeQ19)))) |> dirname
include(joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "TEMP_DELETEABLE", "oq2", "tools", "tests", "q19_octree_geometry_helpers.jl"))
what, root = ARGS[1], mkpath(ARGS[2]); name = length(ARGS) > 2 ? ARGS[3] : "x"
function plate(L)
    tri = G.Tri[]; c(i, j, k) = (L[1] * (i - 0.5), L[2] * (j - 0.5), L[3] * (k - 0.5))
    for q in (((0,0,0),(0,1,0),(1,1,0),(1,0,0)), ((0,0,1),(1,0,1),(1,1,1),(0,1,1)), ((0,0,0),(1,0,0),(1,0,1),(0,0,1)), ((0,1,0),(0,1,1),(1,1,1),(1,1,0)), ((0,0,0),(0,0,1),(0,1,1),(0,1,0)), ((1,0,0),(1,1,0),(1,1,1),(1,0,1)))
        v = map(p -> c(p...), q); push!(tri, (v[1], v[2], v[3]), (v[1], v[3], v[4]))
    end
    tri
end
function case(name, tris, levels, dx, nu, steps, every)
    d = mkpath(joinpath(root, name))
    open(joinpath(d, "model.stl"), "w") do io
        println(io, "solid s"); for t in tris; println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end; println(io, "endsolid s")
    end
    write(joinpath(d, "config.yaml"), """
basic:
  stl_file: [model.stl]
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  reference_area_of_full_model: 2.0
  fluid: {density: 1.25, kinematic_viscosity: $nu}
  flow: {velocity: 10.0}
  simulation: {steps: $steps, slice_output_freq: 1000}
advanced:
  domain: {upstream: 1.0, downstream: 1.5, lateral: 1.0, height: 1.0}
  boundary: {transverse_freestream: true}
  forces: {output_freq: $every}
octree_q19:
  precision: f64
  mesh: {levels: $levels, finest_dx_m: $dx, band_fine: 3, band: 3, wake: {length: 0.0}}
  checkpoint: {every_minutes: 30}
  outputs: {averaging_start_ctu: 0}
""")
    d
end
rows(d) = [split(r, ",") for r in readlines(joinpath(d, "RESULTS", "csv", "forces.csv"))]
run(d; kw...) = redirect_stdout(() -> G.run_case(G.load_case(d); kw...), devnull)
thin = plate((1.0, 1.0, 0.25))
if what == "a"
    d = case("a", thin, 1, 0.125, 0.01, 400, 10); run(d)
    cd_ = Dict(parse(Int, r[1]) => parse(Float64, r[16]) for r in rows(d)[2:end]); w = sum(cd_[s] for s in 360:10:400) / 5
    cfg = G.load_case(d); tri, = G.placed_triangles(cfg); st = G.State(G.generate(tri, cfg.mesh; offset=cfg.offset), cfg, Float64); G.initialise_uniform!(st, 1.0, st.scaling.u_lattice, 0.0, 0.0)
    each = Float64[]; for s in 1:400; G.advance!(st; collect=true); push!(each, G.forces_newton(st)[1] / 125); end
    m = sum(each[351:400]) / 50
    @printf("S9a: rows of steps 360 to 400 %.4f, mean %.4f; every step alone: 399 %.4f, 400 %.4f, mean of 351 to 400 %.4f; difference %+.2f %% (allowed 2) %s\n", cd_[400], w, each[399], each[400], m, 100 * (w / m - 1), abs(w / m - 1) <= 0.02 ? "met" : "MISSED")
elseif what == "b"
    d = case("b_$name", sphere_tris(12, 24; r=0.5), 2, 0.0625, 0.0001, 30, 1); run(d); cp(joinpath(d, "RESULTS", "csv", "forces.csv"), joinpath(root, "forces_$name.csv"); force=true); println("written forces_$name.csv")
else
    a = case("c_whole", thin, 1, 0.125, 0.01, 30, 7); sa = run(a)
    b = case("c_parts", thin, 1, 0.125, 0.01, 20, 7); run(b); case("c_parts", thin, 1, 0.125, 0.01, 30, 7); sb = run(b; resume=true)
    ra = Dict(r[1] => r[4:27] for r in rows(a)); rb = Dict(r[1] => r[4:27] for r in rows(b)); same = all(ra[s] == rb[s] for s in ("1", "7", "14", "21", "28", "30"))
    d = maximum(max(maximum(abs, x.u .- y.u), maximum(abs, x.rho .- y.rho)) for (x, y) in zip(sa.levels, sb.levels))
    println("S9c: largest difference of velocity and density $d; loads of the rows 1, 7, 14, 21, 28, 30 the same: $same ", d == 0 && same ? "met" : "MISSED")
end
