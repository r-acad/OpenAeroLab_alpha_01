using SHA,Printf
const base=@__DIR__
const root=realpath(joinpath(base,"../../../01_PUBLIC_PROJECT_REPOSITORY"))
const testpath=joinpath(root,"tools/tests/cmesh_species_ch_freestream.jl")
function manifest()
    paths=[@__FILE__,joinpath(base,"WATER.md"),testpath,joinpath(base,"WATER_REVIEW.md"),joinpath(base,"check.sh")]
    for (d,_,files) in walkdir(joinpath(root,"src"))
        for f in files
            endswith(f,".jl") && push!(paths,joinpath(d,f))
        end
    end
    join((bytes2hex(sha256(read(p)))*" *"*relpath(p,base)*"\n" for p in sort(paths)))
end
const input=manifest()
const receipt=joinpath(base,"startup.sha256")
@assert occursin("Accepted",read(joinpath(base,"WATER_REVIEW.md"),String))
if ARGS==["register"]
    @assert !ispath(receipt)
    write(receipt,input)
    println("Registered ",bytes2hex(sha256(input)))
    exit()
end
@assert input==read(receipt,String) && only(ARGS)==bytes2hex(sha256(input))
# Load the fixture definitions verbatim, ending just before its first test.
Base.include_string(Main,first(split(read(testpath,String),"@testset";limit=2)),testpath)
function trial(m,tend=nothing)
    f=pair(MESH;air=false,sigma=.8,stage_clock_margin=m)
    c=f.c
    start=inventory(c,c.strip)
    mass=0.;species=0.;source=0.;nr=0;bad=0;seen=0
    reasons=Dict{String,Int}()
    path=joinpath(base,"startup_$(round(Int,100m)).csv")
    @assert !ispath(path)
    try
        P.STRIP_STAGE_OBSERVER[]=(q,stage)->((a,b)=interface_pairs(q);seen+=a;bad+=b)
        open(path,"w") do io
            println(io,"step,elapsed,dt,retries,last_stage,last_reason,last_rejected_dt,mass_boundary,species_boundary,species_source")
            while isnothing(tend) ? c.steps<60 : c.steps<120 && c.elapsed<tend*(1-1.e-7)
                cap=isnothing(tend) ? Inf32 : Float32(tend-c.elapsed)
                P.step_species_ka!(c,.3f0;admission=:deferred,max_dt=cap)
                mass+=c.last_mass_boundary
                species+=c.last_species_boundary
                source+=c.last_species_source
                nr+=c.last_retries
                err=c.last_rejection
                info=isnothing(err) ? (0,:none,0.) : (err.stage,err.reason,err.dt)
                if !isnothing(err)
                    k=string(err.stage,"/",err.reason)
                    reasons[k]=get(reasons,k,0)+1
                end
                println(io,join((c.steps,c.elapsed,f.s.last_global_dt,c.last_retries,info...,c.last_mass_boundary,c.last_species_boundary,c.last_species_source),','))
            end
        end
    finally
        P.STRIP_STAGE_OBSERVER[]=nothing
    end
    finish=inventory(c,c.strip)
    vapour=max(maximum(Array(f.t.alpha)),maximum(Array(f.ts.alpha)))
    cl,cd=G.loads_ka(f.s;mixture_pressure=c.pressure,wallmode=Int32(2)).+P.loads_strip_ka(c.strip)
    em=abs(finish[1]-start[1]-mass)/finish[1]
    ev=abs(finish[4]-start[4]-species-source)
    timeok=isnothing(tend) ? c.steps==60 : abs(c.elapsed-tend)<=1e-7*tend
    ok=timeok && c.valid && finite_state(c) && bad==0 && seen>0 && isfinite(cl) && isfinite(cd) &&
        0<vapour<=1 && finish[4]>0 && all(a->all(x->0<=x<=1,Array(a)),(f.t.alpha,f.ts.alpha)) &&
        em<=1e-9 && ev<=max(1e-15,1e-9*finish[4]) && ev<=1e-6*abs(finish[4]-start[4])
    result=(;m,ok,c.elapsed,c.steps,nr,attempts=c.steps+nr,reasons,bad,seen,em,ev,cl,cd,vapour)
    println(result)
    flush(stdout)
    result
end
function runall()
    ref=trial(.99)
    @assert ref.ok
    accepted=true
    for m in (.90,.75)
        try
            r=trial(m,ref.elapsed)
            accepted &= r.ok
            println("Changes ",m," CL ",r.cl-ref.cl," CD ",r.cd-ref.cd," vapour ",r.vapour-ref.vapour)
        catch err
            err isa InterruptException && rethrow()
            showerror(stdout,err,catch_backtrace())
            println()
            accepted=false
        end
    end
    @assert accepted && input==manifest()
end
runall()
