using Test, HTTP
priv=realpath(joinpath(@__DIR__,"../.."))
pub=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
src="installed" in ARGS ? pub : joinpath(priv,"TEMP_DELETEABLE/fidelity_2d/candidate")
include(joinpath(src,"apps/airfoil_web/src/server.jl"))
const A=AirfoilWeb
const B=A.CFDBackend
@testset "Water step proposal handoff to the free-fluid worker" begin
    function config(m=nothing)
        flow=Dict{String,Any}("cav_domain"=>"free_fluid","cav_fluid"=>"water","alpha_deg"=>2.,"mach"=>.2,"reynolds"=>1e6,"sigma"=>.8)
        isnothing(m) || (flow["cav_stage_clock_margin"]=m)
        req=Dict{String,Any}("airfoil"=>Dict("kind"=>"naca4","id"=>"0012"),"backends"=>["cavitation"],"flow"=>flow)
        checked=A._validated_case(req)
        B._species_ch_config(checked,"foil.dat",checked["flow"],2.,joinpath(priv,"TEMP_DELETEABLE"))
    end
    ref=config()
    @test ref["cav_stage_clock_margin"]==.99
    for m in (.5,.75,.9,.99,1.)
        run=config(m)
        @test run["cav_stage_clock_margin"]==m
        @test run==merge(ref,Dict("cav_stage_clock_margin"=>m))
    end
    for m in (.49,1.01,NaN)
        @test_throws ArgumentError config(m)
    end
end
@testset "Airfoil Lab controls" begin
    web=joinpath(src,"apps/airfoil_web/static")
    script=read(joinpath(web,"scripts/app.js"),String)
    markup=read(joinpath(web,"index.html"),String)
    for id in ("water-factor","water-factor-field","guarded-start","guarded-start-line","jx-trip-line","jx-trip-pair")
        @test count("id=\"$id\"",markup)==1
        @test occursin("el[\"$id\"]",script)
    end
    for s in ("analysis_review","app","engineering")
        @test success(Cmd([Sys.which("node"),"--check",joinpath(web,"scripts",s*".js")]))
    end
end
