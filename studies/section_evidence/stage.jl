using SHA
priv=normpath(@__DIR__,"../..")
pub=normpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY")
base=joinpath(priv,"TEMP_DELETEABLE/section_evidence")
stage=joinpath(base,"candidate")
@assert !ispath(base)
mkpath(stage)
for d in ("apps","src","solvers","third_party","tools","CASES")
    cp(joinpath(pub,d),joinpath(stage,d))
end
for f in ("README.md","AGENTS.md","cases_to_run.example.yaml")
    cp(joinpath(pub,f),joinpath(stage,f))
end
open(joinpath(base,"originals.txt"),"w") do io
    for d in ("apps","tools/tests")
        for (root,_,names) in walkdir(joinpath(stage,d)), n in names
            f=joinpath(root,n)
            println(io,bytes2hex(sha256(read(f)))," *",replace(relpath(f,stage),'\\'=>'/'))
        end
    end
end
println("Staged workbench and tests")
