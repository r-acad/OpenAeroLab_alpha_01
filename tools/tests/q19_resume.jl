# Runs of the CPU octree D3Q19 solver from their case files: a run that is stopped and resumed gives the numbers of the run that
# was not stopped; histories, means and summary agree; and the loads on a mesh of one level do not depend on which steps are written.
#   julia -t 1 --project=src/octree_q19 tools/tests/q19_resume.jl
using Test
using OctreeQ19
const G = OctreeQ19
const PRIVATE = get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "02_PRIVATE_PROJECT_DEVELOPMENT")))
const SCRATCH = mktempdir(mkpath(joinpath(PRIVATE, "TEMP_DELETEABLE", "q19_tests")); prefix="resume_")
include(joinpath(@__DIR__, "q19_octree_geometry_helpers.jl"))

function plate(L)
    tri = G.Tri[]; corner(i, j, k) = (L[1] * (i - 0.5), L[2] * (j - 0.5), L[3] * (k - 0.5))
    for (a, b, c, d) in (((0,0,0),(0,1,0),(1,1,0),(1,0,0)), ((0,0,1),(1,0,1),(1,1,1),(0,1,1)), ((0,0,0),(1,0,0),(1,0,1),(0,0,1)),
                         ((0,1,0),(0,1,1),(1,1,1),(1,1,0)), ((0,0,0),(0,0,1),(0,1,1),(0,1,0)), ((1,0,0),(1,1,0),(1,1,1),(1,0,1)))
        v = map(p -> corner(p...), (a, b, c, d)); push!(tri, (v[1], v[2], v[3]), (v[1], v[3], v[4]))
    end
    tri
end
"Write a case; the same name again keeps the results of the folder."
function case(name, steps; tris=sphere_tris(8, 16; r=0.5), levels=2, dx=0.125, nu=1e-3, every=1, wall_function=false, start="  outputs: {averaging_start_ctu: 0}")
    dir = mkpath(joinpath(SCRATCH, name))
    open(joinpath(dir, "model.stl"), "w") do io
        println(io, "solid s"); for t in tris; println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end; println(io, "endsolid s")
    end
    write(joinpath(dir, "config.yaml"), """
    basic:
      stl_file: [model.stl]
      reference_chord: 1.0
      reference_length_for_meshing: 1.0
      reference_area_of_full_model: 2.0
      fluid: {density: 1.25, kinematic_viscosity: $nu}
      flow: {velocity: 10.0}
      simulation: {steps: $steps, slice_output_freq: 10}
    advanced:
      domain: {upstream: 1.0, downstream: 1.5, lateral: 1.0, height: 1.0}
      boundary: {transverse_freestream: true}
      forces: {output_freq: $every}
    octree_q19:
      precision: f64
      mesh: {levels: $levels, finest_dx_m: $dx, band_fine: 3, band: 3, wake: {length: 0.0}}
      walls: {wall_function: {enabled: $wall_function}}
      checkpoint: {every_minutes: 30}
    $start
    """)
    dir
end
run(dir; kw...) = redirect_stdout(() -> G.run_case(G.load_case(dir); kw...), devnull)
table(dir) = [split(r, ",") for r in readlines(joinpath(dir, "RESULTS", "csv", "forces.csv"))]
column(dir, name) = (t = table(dir); i = findfirst(==(name), t[1]); [parse(Float64, r[i]) for r in t[2:end]])
summary(dir) = G.TOML.parsefile(joinpath(dir, "RESULTS", "octree_run_summary.toml"))
checkpoints(dir) = joinpath(dir, "RESULTS", "checkpoints")
numbers(rows) = [r[4:end] for r in rows]                     # without step, time and inlet speed
same(a, b) = all(x.u == y.u && x.rho == y.rho && x.f == y.f for (x, y) in zip(a.levels, b.levels))

@testset "stopped after 20 steps and resumed, wall function $wf" for wf in (false, true)
    a = case("whole_$wf", 30; wall_function=wf); sa = run(a)
    b = case("parts_$wf", 20; wall_function=wf); run(b); case("parts_$wf", 30; wall_function=wf); sb = run(b; resume=true)
    @test same(sa, sb)
    @test first.(table(b)[2:end]) == string.(1:30) && numbers(table(a)) == numbers(table(b))
    run(b; resume=true); s = summary(b)                                             # the finished run once more: nothing left to do
    @test s["Cd"] ≈ summary(a)["Cd"] rtol = 1e-12
    @test s["Cd_mean"] ≈ summary(a)["Cd_mean"] rtol = 1e-12
    # a run that broke off after step 30 with the checkpoint of step 20 and half a row in its history
    c = case("broken_$wf", 20; wall_function=wf); run(c); keep = joinpath(SCRATCH, "keep.bin"); cp(joinpath(checkpoints(c), "checkpoint_000000020.bin"), keep; force=true)
    case("broken_$wf", 30; wall_function=wf); run(c; resume=true)
    foreach(f -> rm(joinpath(checkpoints(c), f)), readdir(checkpoints(c))); cp(keep, joinpath(checkpoints(c), "checkpoint_000000020.bin"))
    open(io -> print(io, "31,0.0"), joinpath(c, "RESULTS", "csv", "forces.csv"), "a")
    sc = run(c; resume=true)
    @test same(sa, sc) && first.(table(c)[2:end]) == string.(1:30) && numbers(table(a)) == numbers(table(c))
end

@testset "what cannot be continued is refused" begin
    n = case("none", 10)
    @test_throws r"--resume" run(n; resume=true)
    @test !ispath(joinpath(n, "RESULTS"))
    case("whole_false", 30; nu=2e-3)
    @test_throws r"already holds a run" run(joinpath(SCRATCH, "whole_false"))
    case("parts_false", 40; nu=2e-3)
    @test_throws r"another case" run(joinpath(SCRATCH, "parts_false"); resume=true)
end

@testset "a run that ends before its means start has no mean" begin
    q = case("short", 10; start=""); run(q); s = summary(q)
    @test !haskey(s, "Cd_mean") && haskey(s, "mean_note") && 3 <= s["averaging_start_ctu"] <= 4          # one passage through the box, in chords
end

@testset "on a mesh of one level the written loads do not depend on which steps are written" begin
    thin = (; tris=plate((1.0, 1.0, 0.25)), levels=1, nu=0.01)
    a = case("every", 200; thin...); run(a); all_steps = column(a, "Cd")
    b = case("tenth", 200; thin..., every=10); run(b); tenth = column(b, "Cd")       # rows of steps 1, 10, 20 ... 200
    @test tenth[2:end] == all_steps[10:10:200]                                       # a row means the same however many are written
    settled = sum(all_steps[151:200]) / 50
    @test settled > 0.1
    @test sum(tenth[17:21]) / 5 ≈ settled rtol = 0.05                                # steps 160, 170 ... 200: five samples of a flow that still settles
    @test all(x -> abs(x - settled) < 0.1settled, all_steps[151:200])                # no flip from step to step
    c = case("tenth_parts", 129; thin..., every=10); run(c); case("tenth_parts", 200; thin..., every=10); run(c; resume=true)
    @test [r for r in zip(column(c, "Step"), column(c, "Cd")) if r[1] != 129] == collect(zip(column(b, "Step"), tenth))
end
