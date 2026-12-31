module GasRegistration
using SHA
const here=@__DIR__
const root=realpath(joinpath(here,"../../../01_PUBLIC_PROJECT_REPOSITORY"))
const old=realpath(joinpath(here,"../ks_paper_20261114"))
const receipt=joinpath(here,"sa.sha256")
function snapshot()
    files=[joinpath.(here,["sa.jl","gas.sh","METHOD.md","SA.md","SA_REVIEW.md","SPEC.md","study.jl","pressure_metrics.jl","gas.sha256","gas_raw.sha256","analysis.sha256","gas.json","sa_read.jl"])...,
           joinpath.(old,["drive_case.jl","wall_loads.jl"])...,
           joinpath.(root,"apps/airfoil_web/data/references",["rae2822_agard.dat","rae2822_case6_cp.gen"])...]
    for (d,_,names) in walkdir(joinpath(root,"src")),n in names
        endswith(n,".jl") || endswith(n,".toml") || continue
        push!(files,joinpath(d,n))
    end
    join((bytes2hex(sha256(read(p)))*" *"*relpath(p,here)*"\n" for p in sort(unique(files))))
end
function launch()
    @assert occursin("Accepted",read(joinpath(here,"SA_REVIEW.md"),String))
    text=snapshot()
    if ARGS==["register"]
        @assert !isfile(receipt)
        write(receipt,text)
        println("Registered ",bytes2hex(sha256(text)))
        exit()
    end
    @assert length(ARGS)==2 && text==read(receipt,String) && bytes2hex(sha256(text))==ARGS[2]
    arm=first(ARGS)
    @assert arm=="sa" && Threads.nthreads()==12
    @assert !any(k->startswith(k,"JOB_") || (startswith(k,"LUDWIG_") && k ∉ ("LUDWIG_PRIVATE_ROOT","LUDWIG_WEB_NO_BROWSER")),keys(ENV))
    dest=joinpath(here,"results",arm)
    @assert !ispath(dest)
    ENV["JOB_TAG"]=arm; ENV["JOB_CASE"]="case6"; ENV["JOB_SAVE_LEVELS"]="1"
    ENV["JOB_TURB"]="sa"
    ENV["JOB_SA_RATIO"]="3.0"
    ENV["JOB_SA_CB2"]="source"
    ENV["JOB_SA_COMP"]="0"
    println("Case 6 ",arm," data ",dest)
    flush(stdout)
    # Evaluate the stock driver unmodified. Its output base comes from @__DIR__.
    driver=read(joinpath(old,"drive_case.jl"),String)
    driver=replace(driver,"include(joinpath(HERE,\"wall_loads.jl\"))"=>"include("*repr(joinpath(old,"wall_loads.jl"))*")")
    Base.include_string(Main,driver,joinpath(here,"drive_case.jl"))
end
end
GasRegistration.launch()
function export_levels()
    @assert length(LEVEL_SOLVERS)==3
    for (nd,s) in LEVEL_SOLVERS
        n=(NFOIL+2NWAKE)÷nd.NI
        w=wall_loads(M,s,nd.X,nd.Y);ile=argmin(w.x)
        open(joinpath(OUT,"surface_L$n.csv"),"w") do io
            println(io,"x,y,cp,cf,yplus,surface")
            for k in eachindex(w.x)
                println(io,join((w.x[k],w.y[k],w.cp[k],w.cf[k]*(k<=ile ? -1 : 1),w.yplus[k],k<=ile ? "lower" : "upper"),','))
            end
        end
        println("Level ",n," cells ",nd.NI*nd.NJ," node SHA ",GasRegistration.bytes2hex(GasRegistration.sha256(vcat(reinterpret(UInt8,vec(nd.X)),reinterpret(UInt8,vec(nd.Y))))))
    end
    @assert read(joinpath(OUT,"surface_L1.csv"))==read(joinpath(OUT,"surface.csv"))
    @assert GasRegistration.snapshot()==read(GasRegistration.receipt,String)
end
export_levels()
