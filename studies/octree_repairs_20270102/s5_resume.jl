# Rules S5a to S5d and S8: a run that is stopped and resumed must give the numbers of the run that was not stopped.
# Sphere, two levels, 64 bit. After the reviewer's check o9.
using OctreeQ19, Printf
const G = OctreeQ19
const TREE = joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "TEMP_DELETEABLE", get(ENV, "TREE", "oq1"))
include(joinpath(TREE, "tools", "tests", "q19_octree_geometry_helpers.jl"))
const ROOT = mktempdir(joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "TEMP_DELETEABLE"); prefix="resume_")
function case(name, wf, steps; outputs="", nu="0.0001")
    d = joinpath(ROOT, name); mkpath(d)
    open(joinpath(d, "model.stl"), "w") do io
        println(io, "solid s"); for t in sphere_tris(12, 24; r=0.5); println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end; println(io, "endsolid s")
    end
    write(joinpath(d, "config.yaml"), """
basic:
  stl_file: [model.stl]
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  fluid: {density: 1.225, kinematic_viscosity: $nu, speed_of_sound: 343.0}
  flow: {velocity: 10.0}
  simulation: {steps: $steps, slice_output_freq: 10}
advanced:
  domain: {upstream: 1.0, downstream: 1.0, lateral: 1.0, height: 1.0}
  forces: {output_freq: 1}
octree_q19:
  precision: f64
  mesh: {levels: 2, finest_dx_m: 0.0625, band_fine: 3, band: 3, wake: {length: 0.0}}
  walls: {wall_function: {enabled: $wf}}
  checkpoint: {every_minutes: 30}
$outputs""")
    d
end
quiet(f) = redirect_stdout(f, devnull)
run(d; kw...) = quiet(() -> G.run_case(G.load_case(d); kw...))
rows(d) = [split(r, ",") for r in readlines(joinpath(d, "RESULTS", "csv", "forces.csv"))]
summary(d) = G.TOML.parsefile(joinpath(d, "RESULTS", "octree_run_summary.toml"))
bad = Ref(0); met(ok) = (ok || (bad[] += 1); ok ? "  met   " : "  MISSED")
mean_now = "  outputs: {averaging_start_ctu: 0}\n"
for wf in (false, true)
    a = case("whole_$wf", wf, 30; outputs=mean_now); sa = run(a)
    b = case("parts_$wf", wf, 20; outputs=mean_now); run(b); case("parts_$wf", wf, 30; outputs=mean_now); sb = run(b; resume=true)
    d = maximum(max(maximum(abs, x.u .- y.u), maximum(abs, x.rho .- y.rho)) for (x, y) in zip(sa.levels, sb.levels))
    same = rows(a)[end][4:end] == rows(b)[end][4:end]
    println(met(d == 0 && same && sa.forces == sb.forces), @sprintf(" S5a wall function %-5s: 30 steps against 20 + 10: largest difference of velocity and density %.2e, drag %.9f N against %.9f N, last rows with the means the same: %s", wf, d, G.forces_newton(sa)[1], G.forces_newton(sb)[1], same))
    println(met(length(rows(b)) == 31 && [r[1] for r in rows(b)[2:end]] == string.(1:30)), " S5a histories: $(length(rows(b))) rows")
    run(b; resume=true); s = summary(b); last = parse.(Float64, rows(b)[end][[16, 17, 29]])
    println(met(isapprox(s["Cd"], last[1]; rtol=1e-8) && isapprox(s["Cl"], last[2]; rtol=1e-8, atol=1e-14) && isapprox(s["Cd_mean"], last[3]; rtol=1e-8)), " S5b the finished run resumed once more: summary Cd $(s["Cd"]), mean $(s["Cd_mean"]); last row $(last[1]), $(last[3])")
    # broke off at step 30, newest checkpoint of step 20
    c = case("again_$wf", wf, 30; outputs=mean_now); run(c); e1 = case("again20_$wf", wf, 20; outputs=mean_now); run(e1)
    ck = joinpath(c, "RESULTS", "checkpoints"); foreach(f -> rm(joinpath(ck, f)), readdir(ck)); cp(joinpath(e1, "RESULTS", "checkpoints", "checkpoint_000000020.bin"), joinpath(ck, "checkpoint_000000020.bin"))
    open(io -> print(io, "31,0.0"), joinpath(c, "RESULTS", "csv", "forces.csv"), "a")          # a row that was not finished
    r = try run(c; resume=true); "runs to the end" catch e; "stops with: " * first(split(sprint(showerror, e), '\n')) end
    println(met(r == "runs to the end" && [x[1] for x in rows(c)[2:end]] == string.(1:30) && rows(c)[end][4:end] == rows(a)[end][4:end]), " S5c broke off after step 30, checkpoint 20, resumed: $r; $(length(rows(c))) rows, last row as in the unbroken run: $(rows(c)[end][4:end] == rows(a)[end][4:end])")
end
n = case("none", false, 10); m = try run(n; resume=true); "ACCEPTED" catch e; first(split(sprint(showerror, e), '\n')) end
println(met(startswith(m, "--resume") && !ispath(joinpath(n, "RESULTS"))), " S5d resume without a checkpoint: $m; results folder: $(ispath(joinpath(n, "RESULTS")))")
x = case("whole_false", false, 30; nu="0.0002"); m = try run(x); "ACCEPTED" catch e; first(split(sprint(showerror, e), '\n')) end
println(met(occursin("already holds a run", m)), " the same folder run again with twice the viscosity: $m")
q = case("short", false, 10); run(q); s = summary(q)
println(met(!haskey(s, "Cd_mean") && haskey(s, "mean_note") && rows(q)[end][28] == "0"), " S8 a run of 10 steps: $(get(s, "mean_note", "Cd_mean $(get(s, "Cd_mean", "none"))")) Start of the means $(get(s, "averaging_start_ctu", "not stated")) chord times, N_avg $(rows(q)[end][28])")
println(bad[] == 0 ? "ALL LINES MET" : "$(bad[]) LINES MISSED")
GC.gc(); try rm(ROOT; recursive=true, force=true) catch; end
