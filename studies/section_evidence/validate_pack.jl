using Test,JSON3,SHA,TOML
const workspace=realpath(joinpath(@__DIR__,"../../.."))
const candidate=joinpath(workspace,"02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/section_evidence/candidate")
include(joinpath(candidate,"apps/airfoil_web/src/server.jl"))
const A=AirfoilWeb
const B=A.CFDBackend
const P=A.SectionAssessment
const pack=A.SectionDesign.EVIDENCE
function runcheck()
    @test pack!==nothing
    @test pack.gas.winner=="unresolved" && pack.sa.winner=="unresolved"
    @test length(pack.fresh.pressure.rows)==pack.fresh.pressure.all.total
    @test !isnothing(JSON3.read(JSON3.write(A.SectionDesign.catalog())).evidence)
    base=joinpath(@__DIR__,"gregory10")
    t=TOML.parsefile(joinpath(base,"result.toml"))
    cp=Dict("upper"=>Any[],"lower"=>Any[])
    for r in B._csv_rows(joinpath(base,"surface_cp.csv"))
        push!(cp[r["surface"]],[parse(Float64,r["x"]),parse(Float64,r["cp"])])
    end
    for hash in (pack.geometry,pack.imported)
        d=merge(t,Dict("solver_outcome"=>t["outcome"],"foil_sha256"=>hash,"mach"=>0.))
        p=Dict{String,Any}("alpha_deg"=>10.,"backend"=>"lowspeed","diagnostics"=>d,"cp"=>cp,
            "status"=>"completed","cl"=>t["cl"],"cd"=>t["cd"],"cm"=>t["cm"])
        A.SectionFidelity.annotate!(p)
        P.annotate!(p,Dict("airfoil"=>Dict("kind"=>"dat")))
        for format in (:msgpack,:bson)
            out=A.AirfoilWire.decode(A.AirfoilWire.encode(p,format),format)["operating_check"]
            @test out["numerical"]===true
            @test out["pressure"]["all"]["mae"]≈pack.fresh.pressure.all.mae
            @test out["pressure"]["peak"]["error"]≈pack.fresh.pressure.peak.error
            @test out["decision"]==(isempty(pack.fresh.flags) ? "compared" : "review")
        end
        d["foil_sha256"]="other"
        P.annotate!(p,Dict("airfoil"=>Dict("kind"=>"dat")))
        @test p["operating_check"]["decision"]=="screen"
        @test isnothing(p["operating_check"]["reference"])
    end
    @test all(r->r.qualified,pack.archive.b)
    @test all(r->!r.qualified,pack.archive.y)
    @test all(r->r.ok,pack.refine)
    @test all(r->r.closure<=64eps(Float32),pack.beta)
end
@testset "Measured evidence, live evaluation and transport" begin
    runcheck()
end
