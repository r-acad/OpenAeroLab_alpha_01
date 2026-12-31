# Local installation of the reviewed 2D fidelity candidate, keeping exact originals.
using SHA
priv=realpath(joinpath(@__DIR__,"../.."))
pub=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
tmp=joinpath(priv,"TEMP_DELETEABLE/section_evidence")
stage=joinpath(tmp,"candidate")
backup=joinpath(tmp,"previous")
bundle=joinpath(tmp,"ready")
allow=split("""
apps/airfoil_web/src/engineering/SectionDesign.jl
apps/airfoil_web/src/engineering/service.jl
apps/airfoil_web/src/engineering/evidence.jl
apps/airfoil_web/src/engineering/pressure_metrics.jl
apps/airfoil_web/src/engineering/assessment.jl
apps/airfoil_web/src/server.jl
apps/airfoil_web/src/backends/species_backend.jl
apps/airfoil_web/src/diagnostics/time_statistics.jl
apps/airfoil_web/static/engineering.html
apps/airfoil_web/static/styles/engineering.css
apps/airfoil_web/static/scripts/engineering.js
apps/airfoil_web/static/scripts/analysis_review.js
apps/airfoil_web/README.md
tools/tests/section_evidence.jl
apps/airfoil_web/src/backends/cfd_backend.jl
apps/airfoil_web/src/diagnostics/tunnel_window.jl
apps/airfoil_web/src/diagnostics/species_volume.jl""")
digest(p)=bytes2hex(sha256(read(p)))
paths=Dict{String,String}()
for s in eachline(joinpath(tmp,"originals.txt"))
    hash,name=split(s," *";limit=2)
    paths[name]=hash
end
@assert length(allow)==17 && allunique(allow)
@assert !ispath(backup) && !ispath(bundle)
function checked(root,name)
    file=normpath(root,name)
    @assert !isabspath(name)&&!startswith(relpath(file,root),"..")
    parent=file
    while !ispath(parent)
        parent=dirname(parent)
    end
    @assert !startswith(relpath(realpath(parent),root),"..") && !islink(parent)
    file
end
expected=Dict{String,String}()
for name in allow
    from=checked(stage,name)
    target=checked(pub,name)
    if haskey(paths,name)
        @assert isfile(target)&&digest(target)==paths[name] "File changed: $name"
    else
        @assert !ispath(target) "New local file: $name"
    end
    expected[name]=digest(from)
    @assert expected[name]!=get(paths,name,"")
    if !haskey(paths,name)
        body=read(from,String)
        if name=="tools/tests/section_evidence.jl"
            # The public repository requires this exact TEMP_DELETEABLE fallback.
            known="""const PRIVATE=get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(dirname(ROOT),"02_PRIVATE_PROJECT_DEVELOPMENT"))"""
            @assert count(known,body)==1
            body=replace(body,known=>"")
        end
        @assert !occursin(r"(?i)AC75|PRIVATE_PROJECT|it42|validation/|___DEV___|Users[\\/]",body) "Unexpected private content in $name"
    end
end
for label in ARGS[2:end]
    @assert occursin("Madrid $label ENDED exit 0",read(joinpath(@__DIR__,"pids.txt"),String))
end
for review in ("IMPLEMENTATION_REVIEW.md","TUNNEL_REVIEW.md","STUDY_REVIEW.md","WATER_REVIEW.md")
    @assert occursin("Accepted",read(joinpath(@__DIR__,review),String))
end
println("Checked ",length(allow)," paths, approval, original hashes, local data isolation and test receipts.")
report=join((expected[name]*" *"*name*"\n" for name in sort(allow)))
receipt=joinpath(@__DIR__,"candidate.sha256")
if first(ARGS)=="check"
    @assert !ispath(receipt)
    write(receipt,report)
    exit()
end
@assert read(receipt,String)==report
@assert first(ARGS)=="install" && length(ARGS)>=5
mkpath(backup);mkpath(bundle)
for name in allow
    dest=checked(bundle,name)
    mkpath(dirname(dest))
    cp(checked(stage,name),dest)
    @assert digest(dest)==expected[name]
end
touched=String[]
try
    for name in allow
        dest=checked(pub,name)
        old=checked(backup,name)
        mkpath(dirname(dest));mkpath(dirname(old))
        if haskey(paths,name)
            @assert digest(dest)==paths[name]
            mv(dest,old)
        else
            @assert !ispath(dest)
        end
        push!(touched,name)
        mv(checked(bundle,name),dest)
        @assert digest(dest)==expected[name]
    end
    open(joinpath(@__DIR__,"installed.sha256"),"w") do io
        for name in sort(allow)
            println(io,expected[name]," *",name)
        end
    end
catch
    for name in reverse(touched)
        dest=checked(pub,name)
        old=checked(backup,name)
        if isfile(dest)
            @assert digest(dest)==expected[name]
            mv(dest,checked(bundle,name))
        end
        isfile(old) && mv(old,dest)
    end
    rethrow()
end
println("Installed ",length(touched)," files. Originals in TEMP_DELETEABLE/section_evidence/previous.")
