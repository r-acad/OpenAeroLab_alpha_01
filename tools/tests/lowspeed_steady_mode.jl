# Airfoil Lab's low-speed steady mode (the default; request key lowspeed_march): the request, and real CPU workers on the smoke mesh, sharp and
# blunt trailing edge. About five minutes.   julia --startup-file=no --project=apps/airfoil_web tools/tests/lowspeed_steady_mode.jl
using Test, TOML
get!(ENV, "AIRFOIL_LOWSPEED_THREADS", "4")
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "apps", "airfoil_web", "src", "backends", "cfd_backend.jl"))
const B = CFDBackend
const SCRATCH = joinpath(get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(ROOT, "..", "02_PRIVATE_PROJECT_DEVELOPMENT"))), "TEMP_DELETEABLE", "lowspeed_steady_tests")
mkpath(SCRATCH)
flow(; kw...) = merge(Dict{String,Any}("reynolds" => 6e6, "lowspeed_topology" => "sharp", "lowspeed_resolution" => "smoke"), Dict{String,Any}(string(k) => v for (k, v) in kw))
input(f; alpha=4.0, dir="out", kw...) = (s = B._lowspeed_snapshot_check(); B._lowspeed_input(s..., joinpath(s[1], "tools", "naca0012_tmr_sharp_app1201.dat"), B.lowspeed_configuration(f), alpha, dir; kw...))

@testset "the request" begin
    base = input(flow(lowspeed_march="time"))
    @test !haskey(base["knobs"], "PB_MARCH") && base["knobs"]["PB_CPL_AU"] == "0.99" && base["knobs"]["PB_CPL_RESTART"] == "120"
    steady = input(flow()); @test steady == input(flow(lowspeed_march="steady"))                                        # the default
    @test steady["knobs"]["PB_MARCH"] == "steady" && steady["knobs"]["PB_CPL_AU"] == "mesh" && steady["knobs"]["PB_CPL_RESTART"] == "60"
    @test all(k -> k == "knobs" || steady[k] == base[k], keys(base)) && keys(steady) == keys(base)
    @test input(flow(lowspeed_march="steady", lowspeed_cpl_au=0.9))["knobs"]["PB_CPL_AU"] == "0.9"
    @test input(flow(lowspeed_march="steady", lowspeed_gpu=true))["knobs"]["PB_BACKEND"] == "cuda"
    @test_throws "not a low-speed option" B.lowspeed_configuration(flow(lowspeed_mrach="time"))                            # a spelling mistake
    for bad in ("fast", true, 1, nothing)
        @test_throws ArgumentError B.lowspeed_configuration(flow(lowspeed_march=bad))
    end
    for (key, value) in ((:lowspeed_turb_step_relax, 0.5), (:lowspeed_cpl_maxit, 500), (:lowspeed_start, "ramp")), topology in ("sharp", "ch_native")     # settings of the time march
        @test_throws ArgumentError B.lowspeed_configuration(flow(; lowspeed_topology=topology, lowspeed_march="steady", key => value))
        topology == "sharp" && key === :lowspeed_start && continue       # a start is the C+H path's
        @test !haskey(B.lowspeed_configuration(flow(; lowspeed_topology=topology, key => value)), "march")      # an old request keeps its time march
    end
    ch = B.lowspeed_configuration(flow(lowspeed_topology="ch_native", lowspeed_resolution="standard"))
    @test ch["march"] == "steady" && ch["start"] == "lifting"
    @test B.lowspeed_configuration(flow(lowspeed_topology="ch_native", gurney_height=0.01, gurney_mode="lower", lowspeed_resolution="standard"))["march"] == "steady"
    @test B.lowspeed_configuration(flow(lowspeed_march="time", lowspeed_topology="ch_native", lowspeed_resolution="standard"))["topology"] == "ch"
    @test B.lowspeed_capabilities()["march_option"]["default"] == "steady"
end

"One worker run; its result, log and folder."
function worker(f; alpha=4.0, warm=nothing, env=())
    dir = mktempdir(SCRATCH); cfg = input(f; alpha, dir, warm_start=warm); path = joinpath(dir, "input.toml")
    open(io -> TOML.print(io, cfg), path, "w"); log = joinpath(dir, "worker.log")
    ok = success(pipeline(addenv(B._lowspeed_cmd(cfg["snapshot"], path), env...); stdout=log, stderr=log))
    ok || println(last(read(log, String), 3000))
    (; ok, dir, log=read(log, String), r=ok ? TOML.parsefile(joinpath(dir, "result.toml")) : Dict{String,Any}())
end

@testset "the worker" begin
    a = worker(flow(lowspeed_march="steady"))
    @test a.ok && a.r["outcome"] == "STEADY" && a.r["march"] == "steady" && a.r["closing_steps"] >= 2 && a.r["steady_residual"] <= 1e-6
    @test a.r["coarse_start_used"] == false && occursin("fewer than", a.r["coarse_start_why"]) && occursin("PB STEADY MODE: ", a.log) && occursin("PB_MARCH=steady", a.r["knob_receipt"])
    @test count(startswith("ITERATION,"), split(a.log, '\n')) == a.r["steps"] && all(f -> isfile(joinpath(a.dir, f)), ("field_full.msgpack", "surface_cp.csv", "state_checkpoint.pbrestart"))
    saved = joinpath(a.dir, "state_checkpoint.jls"); stop = joinpath(SCRATCH, "stop_$(getpid())"); write(stop, "")
    jobs = [@async(worker(flow(lowspeed_march="time"); warm=saved)), @async(worker(flow(lowspeed_march="steady"); alpha=6.0, warm=saved)),
            @async(worker(flow(lowspeed_march="steady"); env=("AIRFOIL_CANCEL_FILE" => stop,)))]
    t, w, c = fetch.(jobs)
    # the time march, started from the steady mode's state, finds nothing left to change
    @test t.ok && t.r["outcome"] == "STEADY" && t.r["steps"] <= 60 && t.r["march"] == "time" && !occursin("PB_MARCH", t.r["knob_receipt"])
    @test isapprox(t.r["cl"], a.r["cl"]; rtol=1e-6) && isapprox(t.r["cd"], a.r["cd"]; rtol=1e-5)
    # the next angle from the saved flow; a stop request
    @test w.ok && w.r["outcome"] == "STEADY" && occursin("saved flow", w.r["coarse_start_why"]) && w.r["cl"] > a.r["cl"]
    @test c.ok && c.r["outcome"] == "STOPPED" && c.r["steps"] == 1
    println("steps: steady $(a.r["steps"]) cold, $(w.r["steps"]) from 4 to 6 degrees; the time march from the steady state $(t.r["steps"])")
end
