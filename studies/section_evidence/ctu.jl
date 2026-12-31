using Test,JSON3,SHA
const base=@__DIR__
const priv=realpath(joinpath(base,"../.."))
const source=joinpath(priv,"TEMP_DELETEABLE/section_evidence/candidate/apps/airfoil_web/src/diagnostics/tunnel_window.jl")
include(source)
function _csv_rows(path)
    lines=readlines(path)
    header=split(strip(popfirst!(lines)),',')
    [Dict(zip(header,split(strip(line),','))) for line in lines]
end
@testset "Recover the two historical twelve-pass windows" begin
    for line in eachline(joinpath(base,"analysis.sha256"))
        expected,name=split(line," *";limit=2)
        @assert bytes2hex(sha256(read(normpath(base,name))))==expected
    end
    for ref in JSON3.read(read(joinpath(base,"archive.json"))).water
        n=ref.n
        dir=joinpath(priv,"memory/project_docs/_records",(n==60 ? "2026-09-21" : "2026-09-22")*"_cav_series_N$n")
        main=_csv_rows(joinpath(dir,"N$(n)_main.csv"))
        inv=_csv_rows(joinpath(dir,"N$(n)_inventory.csv"))
        times=Dict(k=>[parse(Float64,r[k]) for r in main] for k in ("t_ctu","Cl","Cd"))
        t=_tunnel_window(times,inv,12.,120)
        @test t["status"]==(n==60 ? "within_band" : "changing")
        @test t["cl_mean"]≈ref.cl && t["cd_mean"]≈ref.cd
        @test t["volume"]≈ref.passes && t["relative_spread"]≈ref.spread
        @test t["mass_error"]≈ref.mass && t["closure"]≈ref.closure
        @test t["cl_shift"]≈ref.shift.cl && t["cd_shift"]≈ref.shift.cd
        println(n," ",t)
    end
    println("Tunnel SHA ",bytes2hex(sha256(read(source))))
end
