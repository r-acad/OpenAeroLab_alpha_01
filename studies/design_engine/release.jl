# Freeze a private example and record the actual files used in the release.
using SHA, JSON3
include("../../apps/design_studio/engine.jl")
const E=@__DIR__
const J=joinpath(Studio.ROOT,"apps/design_studio")
key(file)=bytes2hex(sha256(read(file)))
function record(path,bytes)
    if isfile(path)
        @assert read(path,String)==bytes
    else
        write(path,bytes)
    end
end
function main()
    brief=merge(Studio.PRESET,(sizechange=4.,manufacture=1.))
    file=joinpath(J,"Hydrofoil comparison.json")
    record(file,JSON3.write((;schema=1,settings=brief)))
    x=Studio.inputs(JSON3.read(read(file)).settings)
    @assert x==brief && length(Studio.variants(x))==3 && length(Studio.conditions(x))==3
    @assert length(Studio.triplet(0.,x.manufacture))==3
    println("Example matches the 3 shapes x 3 speeds x 3 manufacturing samples.")
    files=filter(isfile,readdir(J;join=true))
    append!(files,[joinpath(E,f) for f in ("PLAN.md","PROTOCOL.md","REVIEW.md","IMPLEMENTATION_REVIEW.md",
        "DELTA_REVIEW.md","AIR_CHECK.md","READING.md","BROWSER.md","ac75.jl","aero.jl","air_check.jl",
        "check.sh","release.jl","core3.out","geometry4.out","server2.out","parse8.out","parse9.out",
        "ac75a.json","ac75a.out","aeroa.json","aeroa.out","air_check.json","air1.out","design1.out")])
    append!(files,[joinpath(Studio.D.DIR,f) for f in ("model.jl","sections.json","Foil Desk.html")])
    for i in 1:6
        path=joinpath(Studio.ROOT,"validation/cav_newton_20261122/ac75f/after/a1/it42/it42_p$(i)_section.json")
        @assert key(path)==Studio.D.SECTIONS[i].profile.sha
        push!(files,path)
    end
    for name in ("jx_backend.jl","dat_import.jl")
        push!(files,joinpath(Studio.WEB,"src/backends",name))
    end
    for name in ("nurbs_airfoil.jl","nurbs_export.jl")
        push!(files,joinpath(Studio.WEB,"src/geometry",name))
    end
    for (dir,_,names) in walkdir(joinpath(Studio.D.PUBLIC,"third_party/JXfoil/src"))
        append!(files,[joinpath(dir,n) for n in names if endswith(n,".jl")])
    end
    a=JSON3.read(read(joinpath(E,"aeroa.json")))
    for (path,digest) in pairs(a.digest)
        file=normpath(Studio.ROOT,String(path))
        @assert key(file)==digest
        push!(files,file)
    end
    ref=joinpath(Studio.WEB,"data/references/naca0012_ladson.dat")
    @assert key(ref)==JSON3.read(read(joinpath(E,"air_check.json"))).source
    push!(files,ref)
    for f in files
        @assert isfile(f)
        if endswith(f,".md")
            for m in eachmatch(r"\]\(([^)]+)\)",read(f,String))
                p=replace(m[1],"%20"=>" ")
                startswith(p,"http") || isfile(normpath(dirname(f),p)) || error("Missing link $p in $f")
            end
        end
    end
    paths=sort(unique(replace.(relpath.(files,Studio.ROOT),'\\'=>'/')))
    manifest=join([key(joinpath(Studio.ROOT,p))*" *"*p*"\n" for p in paths])
    target=joinpath(E,"verified.sha256")
    record(target,manifest)
    println("Verified ",length(paths)," files including ",length(a.digest)," transonic source files. SHA-256 ",key(target))
end
main()
