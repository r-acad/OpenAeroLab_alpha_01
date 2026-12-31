# One march through the installed worker.
#   julia march.jl <job>[_r2] <registration digest>    a registered march
#   julia march.jl smoke|smoke_warm                    software check on the 3,840-cell mesh, 6 steps, cold or from the cold run's checkpoint
include("common.jl")
function gate(f,pairs)
    isfile(here2(f)) || error("$f is missing: the earlier stage has not passed")
    g=TOML.parsefile(here2(f))
    for (k,j) in pairs;g[k]==sha(here2(attempt(j),"result.toml")) || error("$f does not match $j");end
end
"Write the case file and hand over to the worker: outputs in `dir`/`name`, cancel file `dir`/`name`.cancel."
function handover(dir,name,c,cap,warm)
    c["outdir"]=replace(joinpath(dir,name),'\\'=>'/');c["wall_cap"]=cap
    if warm!==nothing
        c["warm_start"]=replace(warm,'\\'=>'/');c["require_warm_start"]=true
    end
    f=joinpath(dir,name*".toml");ispath(f) && error("$f exists")
    mkdir(joinpath(dir,name))
    open(io->TOML.print(io,c;sorted=true),f,"w")
    ENV["AIRFOIL_CANCEL_FILE"]=joinpath(dir,name*".cancel")
    empty!(ARGS);push!(ARGS,f)
    joinpath(LABSRC,"workers","lowspeed_worker.jl")
end
function registered_march(name,digest)
    check_registered(digest);check_sealed()
    job=replace(name,r"_r2$"=>"");j=JOBS[job];relaunch_logged(name)
    c=TOML.parsefile(hl1(j.case*".toml"))
    j.cand && merge!(c["knobs"],knobs_of(candidate()))
    job=="b_cand" && attempt("b_base")
    job in ("c_lab","c_dense") && gate("b_pass.toml",["baseline"=>"b_base","candidate"=>"b_cand"])
    job=="c_dense" && gate("lab_pass.toml",["result"=>"c_lab"])
    handover(S2,name,c,j.cap,j.warm ? hl1(j.case,"state_checkpoint.jls") : nothing)
end
function smoke_march(name)
    dir=joinpath(tempdir(),"hl2_march_smoke");name=="smoke" && (rm(dir;force=true,recursive=true);mkdir(dir))
    c=smokeconf();merge!(c["knobs"],knobs_of((.99,60,1,1)));c["max_steps"]=6
    handover(dir,name,c,60.0,name=="smoke_warm" ? joinpath(dir,"smoke","state_checkpoint.jls") : nothing)
end
include(ARGS[1] in ("smoke","smoke_warm") ? smoke_march(ARGS[1]) : registered_march(ARGS...))
