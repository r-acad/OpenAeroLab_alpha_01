# Airfoil Lab's low-speed CFD with a laminar layer up to the transition that JXfoil predicts (request key lowspeed_transition; off by default): the request,
# JXfoil's points, and one CPU run on the smoke mesh. About two minutes.   julia --startup-file=no --project=third_party/JXfoil tools/tests/lowspeed_transition.jl
using Test, TOML
get!(ENV, "AIRFOIL_LOWSPEED_THREADS", "4")
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "apps", "airfoil_web", "src", "server.jl"))
const B = AirfoilWeb.CFDBackend
const SCRATCH = joinpath(get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(ROOT, "..", "02_PRIVATE_PROJECT_DEVELOPMENT"))), "TEMP_DELETEABLE", "lowspeed_transition_tests")
mkpath(SCRATCH)
const FOIL = joinpath(B.LOWSPEED_VENDOR_SNAPSHOT, "tools", "naca0012_tmr_sharp_app1201.dat")
flow(; kw...) = merge(Dict{String,Any}("reynolds" => 6e6, "lowspeed_topology" => "sharp", "lowspeed_resolution" => "smoke"), Dict{String,Any}(string(k) => v for (k, v) in kw))
quiet(_) = nothing

@testset "the request" begin
    for topology in ("sharp", "ch_native")
        base = B.lowspeed_configuration(flow(lowspeed_topology=topology))
        @test base == B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="turbulent")) && !haskey(base, "transition") && !haskey(base, "ncrit")
        q = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted", ncrit=5))
        @test q["transition"] == "predicted" && q["ncrit"] == 5.0 && all(k -> q[k] == base[k], keys(base))
        @test B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted"))["ncrit"] == 9.0
        for bad in ("laminar", true, nothing); @test_throws ArgumentError B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=bad)); end
    end
    @test_throws "cannot model a Gurney flap" B.lowspeed_configuration(flow(lowspeed_topology="ch_native", lowspeed_resolution="standard", gurney_height=0.01, gurney_mode="lower", lowspeed_transition="predicted"))
    @test B.lowspeed_capabilities()["transition_option"]["default"] == "turbulent"
    ls = B.lowspeed_configuration(flow()); @test B.lowspeed_laminar_nose!(ls, FOIL, 4.0, quiet) === nothing && B.lowspeed_turbulence(ls) == "fully turbulent k-omega SST-2003m"
    @test occursin("no transition model", B.lowspeed_turbulence_note(ls)) && occursin("fixed transition", B.lowspeed_comparison_note(ls))
end

@testset "JXfoil's points" begin
    a = AirfoilWeb.transition_points_for(FOIL, 0.0, 6e6, 9.0); b = AirfoilWeb.transition_points_for(FOIL, 10.0, 6e6, 9.0); e = AirfoilWeb.transition_points_for(FOIL, 0.0, 6e6, 4.0)
    println("alpha 0: ", a.upper, " ", a.lower, "; alpha 10: ", b.upper, " ", b.lower)
    @test a.converged && 0.3 < a.upper.transition < 0.5 && isapprox(a.upper.transition, a.lower.transition; atol=0.02) && a.upper.separation == Inf
    @test b.converged && 0.01 < b.upper.transition < 0.03 && b.upper.separation < b.upper.transition && b.lower.transition > 0.9
    @test e.upper.transition < a.upper.transition                                      # a noisier stream: earlier
    @test B.TRANSITION_PROVIDER[] === AirfoilWeb.transition_points_for
end

@testset "the stations" begin
    set(p) = (B.TRANSITION_PROVIDER[] = p); ls() = B.lowspeed_configuration(flow(lowspeed_transition="predicted")); seen = String[]
    point(u, l) = (f, a, re, n) -> (converged=true, message="", upper=(transition=u[1], separation=u[2]), lower=(transition=l[1], separation=l[2]))
    try
        set(point((0.2, Inf), (1.0, 0.98))); s = ls(); @test B.lowspeed_laminar_nose!(s, FOIL, 4.0, l -> push!(seen, l)) == "0.2,0.9"
        @test s["laminar_nose"]["upper_ends_at"] == "transition" && occursin("limit", s["laminar_nose"]["lower_ends_at"]) && occursin("Laminar up to 0.2000", only(seen))
        @test occursin("laminar", B.lowspeed_turbulence(s)) && occursin("0.2000 on the upper side", B.lowspeed_turbulence_note(s)) && occursin("free transition", B.lowspeed_comparison_note(s))
        set(point((0.02, 0.011), (0.5, 0.6))); s = ls(); @test B.lowspeed_laminar_nose!(s, FOIL, 4.0, quiet) == "0.011,0.5" && s["laminar_nose"]["upper_ends_at"] == "laminar separation"
        set((x...) -> (converged=false, message="stalled", upper=nothing, lower=nothing)); @test_throws "stalled" B.lowspeed_laminar_nose!(ls(), FOIL, 20.0, quiet)
        set(nothing); @test_throws "Restart run.cmd" B.lowspeed_laminar_nose!(ls(), FOIL, 4.0, quiet)
    finally; set(AirfoilWeb.transition_points_for); end
end

@testset "a sweep" begin                                                               # no trend: k jumps where the transition point passes
    sweep = (trend=["one", "two"],); start(; kw...) = B._lowspeed_start(B.lowspeed_configuration(flow(; kw...)), nothing, false, sweep)
    @test start() == (nothing, ["one/state_checkpoint.jls", "two/state_checkpoint.jls"]) && start(lowspeed_transition="predicted") == (nothing, String[])
end

@testset "one point" begin
    case = Dict{String,Any}("airfoil" => Dict{String,Any}("kind" => "naca4", "id" => "0012")); run(f) = (d = mktempdir(SCRATCH); (d, B._lowspeed_point(case, FOIL, f, 2.0, d, quiet, quiet)))
    (da, a), (db, b) = run(flow()), run(flow(lowspeed_transition="predicted"))
    ia, ib = (TOML.parsefile(joinpath(d, "input.toml")) for d in (da, db)); nose = b["diagnostics"]["laminar_nose"]
    @test !haskey(ia["knobs"], "PB_SST_LAMINAR") && !haskey(a["diagnostics"], "laminar_nose") && occursin("fully turbulent", a["diagnostics"]["turbulence"])
    @test tryparse.(Float64, split(ib["knobs"]["PB_SST_LAMINAR"], ',')) ≈ [nose["upper"], nose["lower"]] rtol = 1e-5
    @test all(k -> k in ("knobs", "outdir") || ib[k] == ia[k], keys(ia)) && delete!(ib["knobs"], "PB_SST_LAMINAR") == ia["knobs"]
    @test a["status"] == "completed" && b["status"] == "completed" && occursin("laminar_nose=", b["diagnostics"]["configuration"]) && a["cd"] != b["cd"] && any(n -> occursin("predicted by JXfoil", n), b["notes"])
end
