include("files.jl")
using Test
badsyntax(ex)=ex isa Expr && (ex.head in (:error,:incomplete) || any(badsyntax,ex.args))
@testset "HL1 generation preflight without solver data" begin
    for p in readdir(hl;join=true)
        endswith(p,".jl") || continue
        @test !badsyntax(Meta.parseall(read(p,String)))
    end
    for g in grids
        mesh=TOML.parsefile(here(g*"_mesh.toml"))
        cfg=TOML.parsefile(here(g*".toml"))
        @test pop!(mesh,"mesh_only")
        mesh["outdir"]=cfg["outdir"]
        @test mesh==cfg
        @test cfg["knobs"]["PB_BACKEND"]=="cuda"
        @test !haskey(cfg,"warm_start")
        @test !isdir(here(g))
    end
    @test all(isfile,[hlfoil,ladfile,exehl,published,joinpath(labroot,"manifests/lowspeed_snapshot_manifest_s1030.toml")])
    xy=[parse.(Float64,split(line)) for line in readlines(hlfoil)[2:end] if !isempty(strip(line))]
    @test length(xy)==1201 && argmin(first.(xy))==601 && first(xy)==last(xy)
    @test all(isfile(joinpath(d,f)) for i in 1:2 for d in olddirs(i) for f in ["input.toml","result.toml","surface_cp.csv","solver.log"])
    @test length(findall(==("lab"),grids))==1
    @test all(!isempty(treefiles(d)) for d in [joinpath(labroot,"src"),pbsnap,joinpath(public_tree,"third_party/JXfoil")])
    if isfile(here("../section_evidence/p10.out"))
        t=TOML.parsefile(here("../section_evidence/gregory10/result.toml"))
        @test length(meshkeys(t,here("../section_evidence/p10.out")).remap)==2
        include(joinpath(labroot,"src/server.jl"))
        include("admit.jl")
        @test isempty(cfd_admit(t,here("../section_evidence/gregory10")).flags)
        for (k,v) in [("mass_step_err_max",1.),("outcome","INCOMPLETE"),("steady_residual",1.),("cd_pressure",1.),("mesh_gate_failures",["bad"])]
            @test !isempty(cfd_admit(merge(t,Dict(k=>v)),here("../section_evidence/gregory10")).flags)
        end
    end
end
