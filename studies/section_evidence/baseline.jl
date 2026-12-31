using SHA
const here=@__DIR__
const pub=realpath(joinpath(here,"../../../01_PUBLIC_PROJECT_REPOSITORY"))
const baseline=joinpath(here,"baseline")
const staged=normpath(here,"../../TEMP_DELETEABLE/section_evidence/candidate")
const allow=split("""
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
const digest(p)=bytes2hex(sha256(read(p)))
if ARGS==["preserve"]
    @assert !ispath(baseline)
    files=filter(f->isfile(joinpath(pub,f)),allow)
    for name in files
        to=joinpath(baseline,name)
        mkpath(dirname(to))
        cp(joinpath(pub,name),to)
        @assert digest(to)==digest(joinpath(pub,name))
    end
    write(joinpath(here,"baseline.sha256"),join((digest(joinpath(baseline,f))*" *"*relpath(joinpath(baseline,f),here)*"\n" for f in files)))
    println("Preserved ",length(files)," pre-installation sources.")
    exit()
end
@assert ARGS==["verify"]
for group in ("baseline","pressure","gas","refinement","analysis","gas_raw","fresh_raw","refine_raw","beta","beta_raw","sa","sa_raw","saved","saved_raw")
    receipt=joinpath(here,group*".sha256")
    startswith(group,"saved") && !isfile(receipt) && continue
    count=0
    for row in eachline(receipt)
        expected,name=split(row," *";limit=2)
        file=normpath(here,name)
        src=relpath(file,pub)
        # Registration refers to the previous Lab server. Recheck its exact preserved bytes.
        if group=="pressure" && !startswith(src,"..") && isfile(joinpath(baseline,src))
            file=joinpath(baseline,src)
        elseif group=="beta" && !startswith(relpath(file,staged),"..")
            file=joinpath(pub,relpath(file,staged))
        end
        @assert digest(file)==expected file
        count+=1
    end
    println(group," verified ",count)
end
