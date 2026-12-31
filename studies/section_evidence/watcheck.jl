# Production sampling on a real two-block CPU fixture, 60 accepted steps.
using Test,Printf,SHA
const priv=realpath(joinpath(@__DIR__,"../.."))
const root=joinpath(priv,"TEMP_DELETEABLE/section_evidence/candidate")
const testpath=joinpath(root,"tools/tests/cmesh_species_ch_freestream.jl")
const source=joinpath(root,"apps/airfoil_web/src")
include(joinpath(source,"diagnostics/convergence.jl"))
Base.include_string(Main,first(split(read(testpath,String),"@testset";limit=2)),testpath)
const species=joinpath(source,"backends/species_backend.jl")
const body=read(species,String)
const excerpt=body[first(findfirst("function _species_vapor_volume",body)):first(findfirst("\"\"\"The result.toml entries",body))-1]
Base.include_string(Main,excerpt,species)
@testset "Species history on physical two-block water cells" begin
    @test occursin("function _species_march",excerpt)
    f=pair(MESH;air=false,sigma=.8,stage_clock_margin=.99)
    c=f.c
    dir=mktempdir(joinpath(priv,"TEMP_DELETEABLE/section_evidence"))
    cfg=Dict{String,Any}("cav_fluid"=>"water","steps"=>60,"mass_ceiling"=>.1,"mass_net_limit"=>.1,
        "outdir"=>dir,"cav_history_stride"=>5,"cav_duration_ctu"=>100.)
    volumes=Float64[]
    function sample()
        integral=0.
        for q in (c,c.strip)
            s=q.solver
            g=s.g
            for j in 1:s.NJ,i in 1:s.NI
                integral+=Float64(q.tem.alpha[i+g,j+g])*Float64(s.vol[i,j])
            end
        end
        push!(volumes,integral)
        cl,cd=G.loads_ka(f.s;mixture_pressure=c.pressure,wallmode=Int32(2)).+P.loads_strip_ka(c.strip)
        # Isolate the same force and volume sampler from the steady divergence guard.
        (;raw=0.,scaled=0.,l2=0.,mass_net=0.,cl,cd,cm=0.)
    end
    march=_species_march(cfg,c,false,f.speed;advance! = ()->P.step_species_ka!(c,.3f0;admission=:deferred),sample)
    @test c.steps==60 && finite_state(c)
    @test length(march.history)==length(volumes)==13
    @test volumes[end]>0
    @test volumes≈[h["vapor_volume"] for h in march.history]
    lines=readlines(joinpath(dir,"iteration_history.csv"))
    @test endswith(lines[1],",vapor_volume")
    @test volumes≈[parse(Float64,last(split(line,','))) for line in lines[2:end]]
    println("Species backend SHA ",bytes2hex(sha256(read(species))))
end
