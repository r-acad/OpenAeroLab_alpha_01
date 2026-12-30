# Airfoil Lab's low-speed CFD with a laminar layer up to the transition that the solver predicts from its own surface pressure (request key
# lowspeed_transition; the default of the steady mode): the request, the result's record and note, and two CPU runs on the smoke mesh. About two minutes.
#   julia --startup-file=no --project=third_party/JXfoil tools/tests/lowspeed_transition.jl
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
        base = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="turbulent")); @test !haskey(base, "transition") && !haskey(base, "ncrit")
        @test B.lowspeed_configuration(flow(lowspeed_topology=topology)) == B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted"))
        time = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_march="time")); @test !haskey(time, "transition")          # the time march cannot predict it
        @test time == B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_march="time", lowspeed_transition="turbulent"))
        q = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted", ncrit=5))
        @test q["transition"] == "predicted" && q["ncrit"] == 5.0 && all(k -> q[k] == base[k], keys(base))
        @test B.lowspeed_transition_knob!(Dict{String,Any}(), q) == Dict("PB_SST_NCRIT" => "5") && isempty(B.lowspeed_transition_knob!(Dict{String,Any}(), base))
        @test B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted"))["ncrit"] == 9.0
        @test_throws "steady mode" B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition="predicted", lowspeed_march="time"))
        for bad in ("laminar", true, nothing); @test_throws ArgumentError B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=bad)); end
    end
    flap = B.lowspeed_configuration(flow(lowspeed_topology="ch_native", lowspeed_resolution="standard", gurney_height=0.01, gurney_mode="lower", lowspeed_transition="predicted"))
    @test flap["transition"] == "predicted" && haskey(flap, "baffle")                                                     # the solver sees the flap: no panel code in between
    @test B.lowspeed_capabilities()["transition_option"]["default"] == "predicted"
    named(; kw...) = AirfoilWeb._validated_case(Dict("airfoil" => Dict("kind" => "naca4", "id" => "0012"), "backends" => ["lowspeed"],
        "flow" => Dict{String,Any}("reynolds" => 3e6, "alpha_deg" => 2.0, (string(k) => v for (k, v) in kw)...)))["flow"]["lowspeed_transition"]
    @test named() == "predicted" && named(lowspeed_march="time") == "turbulent" && named(lowspeed_transition="turbulent") == "turbulent"    # a saved study states it
end

@testset "the separation correction (request key lowspeed_separation)" begin
    for topology in ("sharp", "ch_native"), layer in ("turbulent", "predicted")
        base = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=layer)); @test !haskey(base, "separation") && isempty(B.lowspeed_separation_knob!(Dict{String,Any}(), base))
        @test base == B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=layer, lowspeed_separation="standard"))
        q = B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=layer, lowspeed_separation="corrected")); @test merge(base, Dict("separation" => "corrected")) == q
        @test B.lowspeed_separation_knob!(Dict{String,Any}(), q) == Dict("PB_SST_SEPARATION" => "griffin2026")
        @test occursin("Griffin", B.lowspeed_turbulence(q)) && !occursin("Griffin", B.lowspeed_turbulence(base))
        for bad in ("griffin2026", true, nothing); @test_throws ArgumentError B.lowspeed_configuration(flow(lowspeed_topology=topology, lowspeed_transition=layer, lowspeed_separation=bad)); end
    end
    @test "lowspeed_separation" in B.LOWSPEED_REQUEST_KEYS && B.lowspeed_capabilities()["separation_option"]["default"] == "standard"
end

@testset "the result" begin
    ls = B.lowspeed_configuration(flow(lowspeed_transition="turbulent")); @test B.lowspeed_laminar_part(Dict{String,Any}()) === nothing && B.lowspeed_turbulence(ls) == "fully turbulent k-omega SST-2003m"
    @test occursin("no transition model", B.lowspeed_turbulence_note(ls)) && occursin("fixed transition", B.lowspeed_comparison_note(ls))
    ls = B.lowspeed_configuration(flow(lowspeed_transition="predicted", ncrit=5))
    record(ru) = Dict("transition" => Dict{String,Any}("upper" => 0.2, "lower" => 0.9, "upper_ends_at" => "separation", "lower_ends_at" => "limit", "ncrit" => 5.0, "moves" => 3, "upper_reading" => ru, "lower_reading" => 0.9))
    q = B.lowspeed_laminar_part(record(0.2004)); @test q["upper_ends_at"] == "laminar separation" && q["upper"] == 0.2 && q["moves"] == 3        # a result saved before the way behind separation
    d = record(0.2); merge!(d["transition"], Dict("upper_attached_to" => 0.183, "lower_attached_to" => 0.9)); d = B.lowspeed_laminar_part(d)
    @test d["upper_ends_at"] == "transition behind laminar separation at 0.1830" && d["lower_ends_at"] == "the limit of 0.9 chord"
    @test occursin("0.2000 on the upper side (transition behind laminar separation at 0.1830)", B.lowspeed_turbulence_note(ls, d))
    @test occursin("0.2000 on the upper side (laminar separation)", B.lowspeed_turbulence_note(ls, q)) && !occursin("asks for", B.lowspeed_turbulence_note(ls, q))
    # what the stations were read from: the pressure, or the wall friction as well when the record says so
    f = record(0.2); f["transition"]["separation"] = "pressure and friction"; f = B.lowspeed_laminar_part(f); p = record(0.2); p["transition"]["separation"] = "pressure"; p = B.lowspeed_laminar_part(p)
    @test q["read_from"] == p["read_from"] == "surface pressure" && p["source"] == q["source"] == "the CFD's own surface pressure, e^N method" && f["source"] == "the CFD's own surface pressure and wall friction, e^N method"
    @test occursin("own surface pressure at Ncrit", B.lowspeed_turbulence_note(ls, p)) && occursin("own surface pressure and wall friction at Ncrit", B.lowspeed_turbulence_note(ls, f))
    # a run that went back to an earlier converged flow says so; others do not carry the entry
    v = record(0.2031); v["transition"]["returned_to_step"] = 1325; v = B.lowspeed_laminar_part(v); @test v["returned_to_step"] == 1325 && !haskey(q, "returned_to_step")
    @test occursin("the result rests on the converged flow of step 1325, whose points stand within 0.0031 chord", B.lowspeed_turbulence_note(ls, v)) && !occursin("ran out", B.lowspeed_turbulence_note(ls, q))
slow = B.lowspeed_configuration(flow(lowspeed_transition="predicted", reynolds=2e5))                                # long laminar bubbles: told in the note
@test occursin("Below a Reynolds number of 500,000", B.lowspeed_turbulence_note(slow, q)) && !occursin("Below a Reynolds", B.lowspeed_turbulence_note(ls, q))
@test isempty(B.lowspeed_transition_caution(ls)) && isempty(B.lowspeed_transition_caution(B.lowspeed_configuration(flow(reynolds=2e5, lowspeed_transition="turbulent"))))
@test occursin("asks for 0.2600", B.lowspeed_turbulence_note(ls, B.lowspeed_laminar_part(record(0.26)))) && occursin("free transition", B.lowspeed_comparison_note(ls)) && occursin("laminar", B.lowspeed_turbulence(ls))
end

@testset "a sweep" begin                                                               # no trend: k jumps where the transition point passes
    sweep = (trend=["one", "two"],); start(; kw...) = B._lowspeed_start(B.lowspeed_configuration(flow(; kw...)), nothing, false, sweep)
    @test start(lowspeed_transition="turbulent") == (nothing, ["one/state_checkpoint.jls", "two/state_checkpoint.jls"]) && start() == (nothing, String[])
    @test startswith(B.lowspeed_next_start(flow(lowspeed_transition="turbulent"), sweep), "Trend") && B.lowspeed_next_start(flow(), sweep) == "Fresh start" == B.lowspeed_next_start(flow(lowspeed_transition="turbulent"), (trend=["one"],))
end

@testset "the polar measured with grit strips" begin                                   # only beside a layer turbulent from the nose
    polar(backends; kw...) = AirfoilWeb.AirfoilReferenceData.reference_for_case(AirfoilWeb._validated_case(Dict("airfoil" => Dict("kind" => "naca4", "id" => "0012"), "backends" => backends,
        "flow" => Dict{String,Any}("reynolds" => 6e6, "mach" => 0.15, "alpha_deg" => 10.0, (string(k) => v for (k, v) in kw)...))))
    @test polar(["lowspeed"]) === nothing === polar(["xfoil", "lowspeed"]) === polar(["lowspeed"]; lowspeed_transition="predicted")
    @test all(q -> occursin("80-grit", q["name"]), (polar(["lowspeed"]; lowspeed_transition="turbulent"), polar(["lowspeed"]; lowspeed_march="time"), polar(["jxfoil"])))
end

@testset "two points" begin
    case = Dict{String,Any}("airfoil" => Dict{String,Any}("kind" => "naca4", "id" => "0012")); run(f) = (d = mktempdir(SCRATCH); (d, B._lowspeed_point(case, FOIL, f, 2.0, d, quiet, quiet)))
    (da, a), (db, b) = run(flow(lowspeed_transition="turbulent")), run(flow(ncrit=5))
    ia, ib = (TOML.parsefile(joinpath(d, "input.toml")) for d in (da, db)); nose = b["diagnostics"]["laminar_nose"]; println(nose)
    @test !haskey(ia["knobs"], "PB_SST_NCRIT") && !haskey(a["diagnostics"], "laminar_nose") && occursin("fully turbulent", a["diagnostics"]["turbulence"])
    @test ib["knobs"]["PB_SST_NCRIT"] == "5" && 0 < nose["upper"] <= 0.9 && 0 < nose["lower"] <= 0.9 && nose["ncrit"] == 5 && nose["moves"] >= 1
    @test all(k -> k in ("knobs", "outdir") || ib[k] == ia[k], keys(ia)) && delete!(ib["knobs"], "PB_SST_NCRIT") == ia["knobs"]
    @test a["status"] == "completed" && b["status"] == "completed" && occursin("transition=predicted", b["diagnostics"]["configuration"]) && a["cd"] != b["cd"] && any(n -> occursin("own surface pressure", n), b["notes"])
end
