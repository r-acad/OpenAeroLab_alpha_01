using Test

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "apps", "airfoil_web", "src", "backends", "cfd_backend.jl"))
using .CFDBackend

@testset "solver settings of the steady runs" begin

    automatic=CFDBackend.lowspeed_configuration(Dict{String,Any}("reynolds"=>3e6))
    @test (automatic["topology"],automatic["march"],automatic["start"],automatic["mut_base"])==("ch","steady","lifting","committed")
    base = Dict{String,Any}("reynolds"=>3e6,"lowspeed_topology"=>"sharp")
    marched = merge(copy(base), Dict{String,Any}("lowspeed_march"=>"time"))
    sharp = CFDBackend.lowspeed_configuration(marched)
    sharp_input = CFDBackend._lowspeed_input("snapshot", "commit", "foil.dat", sharp, 0.0, @__DIR__)
    @test sharp_input["dt"] == 0.25 && !haskey(sharp_input["knobs"], "PB_MARCH")
    @test sharp_input["knobs"]["PB_CPU_LAUNCH"] == "balanced"
    @test sharp_input["knobs"]["PB_TURB_STEP_RELAX"]=="0.5"
    @test sharp_input["steady_tol"] == 1e-6
    @test sharp_input["turb_steady_tol"] == 1e-7
    ch = CFDBackend.lowspeed_ch_configuration(marched)
    ch_knobs = CFDBackend._lowspeed_ch_knobs(ch, 0.002)
    # a thick base has more cells along the wake (the mesh check on neighbouring cells refused bases above about 0.0075 c)
    @test ch_knobs["PB_MESH"] == ch["mesh"] == CFDBackend._lowspeed_ch_knobs(ch, 0.006)["PB_MESH"] && endswith(ch["mesh"], ",80,64")
    @test all(CFDBackend._lowspeed_ch_knobs(ch, g)["PB_MESH"] == replace(ch["mesh"], ",80,64"=>",80,72") for g in (0.0061, 0.02, 0.0299))
    @test ch_knobs["PB_DT"] == "0.25" && ch_knobs["PB_START"] == "ramp" && !haskey(ch_knobs, "PB_MARCH")
    steady_knobs = CFDBackend._lowspeed_ch_knobs(CFDBackend.lowspeed_ch_configuration(base), 0.002)
    @test steady_knobs["PB_MARCH"] == "steady" && steady_knobs["PB_START"] == "kutta" && !haskey(steady_knobs, "PB_START_RAMP")
    @test ch_knobs["PB_CPU_LAUNCH"] == "balanced"
    @test ch_knobs["PB_TURB_STEP_RELAX"]=="0.5"
    @test ch_knobs["PB_CPL_AU"]=="0.95"
    overridden=CFDBackend.lowspeed_configuration(merge(copy(marched),Dict{String,Any}("lowspeed_turb_step_relax"=>1.)))
    @test CFDBackend._lowspeed_input("snapshot","commit","foil.dat",overridden,0.,@__DIR__)["knobs"]["PB_TURB_STEP_RELAX"]=="1.0"
    tuned=merge(copy(base),Dict{String,Any}("lowspeed_cpl_au"=>0.95))
    @test CFDBackend._lowspeed_input("snapshot","commit","foil.dat",CFDBackend.lowspeed_configuration(tuned),0.,@__DIR__)["knobs"]["PB_CPL_AU"]=="0.95"
    @test CFDBackend._lowspeed_ch_knobs(CFDBackend.lowspeed_ch_configuration(tuned),0.002)["PB_CPL_AU"]=="0.95"
    @test_throws ArgumentError CFDBackend.lowspeed_configuration(merge(copy(base),Dict{String,Any}("lowspeed_cpl_au"=>0.)))
    @test parse(Float64,ch_knobs["PB_STEADY_TOL"]) == 1e-6
    @test parse(Float64,ch_knobs["PB_TURB_STEADY_TOL"]) == 1e-7
    relaxed=merge(copy(base),Dict{String,Any}("lowspeed_steady_tol"=>1e-4,"lowspeed_turb_steady_tol"=>1e-4))
    relaxed_sharp=CFDBackend.lowspeed_configuration(relaxed)
    @test CFDBackend._lowspeed_input("snapshot", "commit", "foil.dat", relaxed_sharp, 0.0, @__DIR__)["steady_tol"] == 1e-4
    relaxed_ch=CFDBackend.lowspeed_ch_configuration(merge(copy(relaxed),Dict{String,Any}("lowspeed_topology"=>"ch_native")))
    @test parse(Float64,CFDBackend._lowspeed_ch_knobs(relaxed_ch,0.002)["PB_TURB_STEADY_TOL"]) == 1e-4
    @test_throws ArgumentError CFDBackend.lowspeed_configuration(merge(copy(base),Dict{String,Any}("lowspeed_steady_tol"=>1e-2)))
    gpu = merge(copy(marched), Dict{String,Any}("lowspeed_gpu"=>true))
    @test CFDBackend._lowspeed_input("snapshot", "commit", "foil.dat", CFDBackend.lowspeed_configuration(gpu), 0.0, @__DIR__)["knobs"]["PB_CPU_LAUNCH"] == "fixed"
    @test CFDBackend._lowspeed_ch_knobs(CFDBackend.lowspeed_ch_configuration(gpu), 0.002)["PB_CPU_LAUNCH"] == "fixed"
    baseline = merge(copy(base), Dict{String,Any}("lowspeed_topology"=>"ch_native", "lowspeed_march"=>"time", "lowspeed_start"=>"ramp"))
    control = CFDBackend.lowspeed_configuration(baseline)
    @test control["ch_source"] == "native"
    @test CFDBackend._lowspeed_ch_knobs(control, 0.002)["PB_START"] == "ramp"
    @test CFDBackend._lowspeed_ch_knobs(control, 0.002)["PB_TURB_MUT_BASE"] == "committed"
    refined = CFDBackend.lowspeed_configuration(merge(copy(baseline), Dict{String,Any}("lowspeed_resolution"=>"fine")))
    @test CFDBackend._lowspeed_ch_knobs(refined, 0.002)["PB_MESH_LEVEL"] == "2"
    @test CFDBackend._lowspeed_ch_knobs(control, 0.002)["PB_MESH_LEVEL"] == "1"
    message=CFDBackend._lowspeed_convergence_message(Dict("outcome"=>"INCOMPLETE", "steps"=>200),
        Dict("status"=>"loads_stable_flow_unsettled", "reason"=>"equation residual limits have not passed", "converged"=>false))
    @test occursin("Recent load stability does not establish the final CL/CD",message)
end

@testset "Low-speed Krylov defaults, request overrides and capabilities" begin
    function request_knobs(flow)
        settings=CFDBackend.lowspeed_configuration(flow)
        if get(settings,"topology",nothing)=="ch"
            return settings,CFDBackend._lowspeed_ch_knobs(settings,0.002)
        end
        settings,CFDBackend._lowspeed_input("snapshot","commit","foil.dat",settings,12.,@__DIR__)["knobs"]
    end
    routes=(
        (Dict{String,Any}("lowspeed_topology"=>"sharp"),60,"mesh"),
        (Dict{String,Any}("lowspeed_topology"=>"sharp","lowspeed_march"=>"time"),120,"0.99"),
        (Dict{String,Any}("lowspeed_topology"=>"ch_native"),60,"mesh"),
        (Dict{String,Any}("gurney_height"=>0.01,"gurney_mode"=>"lower"),60,"mesh"),
        (Dict{String,Any}(),60,"mesh"))
    for (route,restart,au) in routes
        flow=merge(Dict{String,Any}("reynolds"=>3e6),route)
        settings,knobs=request_knobs(flow)
        @test knobs["PB_CPL_RESTART"]==string(restart)
        @test knobs["PB_CPL_MAXIT"]=="300"
        @test knobs["PB_CPL_AU"]==au
        @test knobs["PB_TURB_STEP_RELAX"]=="0.5"
        @test settings["steady_tol"]==1e-6
        @test settings["turb_steady_tol"]==1e-7
        _,overridden=request_knobs(merge(flow,Dict("lowspeed_march"=>"time","lowspeed_cpl_restart"=>45,"lowspeed_cpl_maxit"=>900)))
        @test overridden["PB_CPL_RESTART"]=="45"
        @test overridden["PB_CPL_MAXIT"]=="900"
        for (key,value) in (("lowspeed_cpl_restart",0),("lowspeed_cpl_restart",121),
                            ("lowspeed_cpl_restart",30.5),("lowspeed_cpl_restart",true),
                            ("lowspeed_cpl_maxit",0),("lowspeed_cpl_maxit",10001),
                            ("lowspeed_cpl_maxit",1.5),("lowspeed_cpl_maxit",false),
                            ("lowspeed_cpl_maxit",NaN),("lowspeed_cpl_restart",Inf),
                            ("lowspeed_cpl_restart",nothing),("lowspeed_cpl_restart",[60]),
                            ("lowspeed_cpl_restart",Dict("value"=>60)),
                            ("lowspeed_cpl_maxit",nothing),("lowspeed_cpl_maxit",[300]),
                            ("lowspeed_cpl_maxit",Dict("value"=>300)))
            @test_throws ArgumentError CFDBackend.lowspeed_configuration(merge(flow,Dict{String,Any}("lowspeed_march"=>"time",key=>value)))
        end
    end
    for (restart,maxit) in ((1,1),(120,10000))
        controls=CFDBackend.lowspeed_iteration_controls(Dict("lowspeed_cpl_restart"=>restart,"lowspeed_cpl_maxit"=>maxit))
        @test controls["PB_CPL_RESTART"]==string(restart)
        @test controls["PB_CPL_MAXIT"]==string(maxit)
    end
    capability=CFDBackend.lowspeed_capabilities()["krylov"]
    @test capability["request_keys"]==["lowspeed_cpl_restart","lowspeed_cpl_maxit"]
    @test capability["restart_bounds"]==[1,120]
    @test capability["maxit_bounds"]==[1,10000]
    @test capability["true_residual_required"]===true
    for (route,restart) in (("steady",60),("time_sharp",120),("time_ch",60))
        @test capability["defaults"][route]==Dict("restart"=>restart,"maxit"=>300)
    end
end
