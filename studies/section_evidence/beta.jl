module BetaRegistration
using SHA
const base=@__DIR__
const priv=realpath(joinpath(base,"../.."))
const root=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
const diagnostic=joinpath(root,"tools/cmesh_species_diagnostics.jl")
const candidate=joinpath(priv,"TEMP_DELETEABLE/section_evidence/candidate")
const sampler=joinpath(candidate,"apps/airfoil_web/src/diagnostics/species_volume.jl")
const receipt=joinpath(base,"beta.sha256")
function snapshot()
    list=[@__FILE__,sampler,diagnostic,joinpath(candidate,"tools/cmesh_species_diagnostics.jl"),
        joinpath.(base,["BETA.md","BETA_REVIEW.md","refinement.sha256","refine_raw.sha256"])...]
    @assert read(diagnostic)==read(list[4])
    for f in ("refinement.sha256","refine_raw.sha256"),line in eachline(joinpath(base,f))
        expected,name=split(line," *";limit=2)
        @assert bytes2hex(sha256(read(normpath(base,name))))==expected name
    end
    join((bytes2hex(sha256(read(p)))*" *"*relpath(p,base)*"\n" for p in list))
end
function launch()
    @assert occursin("Accepted",read(joinpath(base,"BETA_REVIEW.md"),String))
    text=snapshot()
    if ARGS==["register"]
        @assert !ispath(receipt)
        write(receipt,text)
        println("Registered ",bytes2hex(sha256(text)))
        exit()
    end
    @assert text==read(receipt,String) && bytes2hex(sha256(text))==only(ARGS)
    s=read(joinpath(base,"water.jl"),String)
    setup=first(split(s,"function manifest()";limit=2))
    fixture=last(split(s,"# Load the fixture";limit=2))
    fixture=replace(fixture," definitions verbatim, ending just before its first test."=>"",
        "startup_"=>"beta_","input==manifest()"=>"BetaRegistration.snapshot()==read(BetaRegistration.receipt,String)",
        "    println(result)"=>"    observe(f,result,path)\n    println(result)")
    setup*fixture
end
end
function observe(f,r,path)
    c=f.c
    original=replace(path,"beta_"=>"startup_")
    @assert read(original)==read(path)
    old=TOML.parsefile(original*".toml")
    @assert old["nr"]==r.nr && old["steps"]==r.steps && old["cl"]==r.cl && old["cd"]==r.cd && old["vapour"]==r.vapour
    current=SpeciesVolume.inventory(c)
    peak=0.
    volume=0.
    closure=0.
    for (q,a) in ((c,cmesh_species_fields(c)),(c.strip,cmesh_species_strip_fields(c)))
        s=q.solver
        g=s.g
        for j in 1:s.NJ,i in 1:s.NI
            v=a.beta[i+g,j+g]
            peak=max(peak,v)
            volume+=v*s.vol[i,j]
            closure=max(closure,abs(a.phase_volume_sum[i+g,j+g]-1))
        end
    end
    @assert 0<peak<=1 && peak==current.peak && volume>0 && volume≈current.volume && closure==current.closure<=64eps(Float32)
    open(path*".observation","w") do io
        TOML.print(io,Dict("peak"=>peak,"volume"=>volume,"closure"=>closure))
    end
    println("BETA ",r.m," ",r.divisor," ",(peak,volume,closure))
end
include(BetaRegistration.sampler)
const code=BetaRegistration.launch()
if !isempty(code)
    # The fixture defines CMeshCavSpecies and KernelAbstractions before the host reader is needed.
    setup,body=split(code,"function trial(";limit=2)
    Base.include_string(Main,setup,joinpath(BetaRegistration.base,"observer.jl"))
    include(BetaRegistration.diagnostic)
    Base.include_string(Main,"function trial("*body,joinpath(BetaRegistration.base,"observer.jl"))
end
