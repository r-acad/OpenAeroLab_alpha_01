using SHA,JSON3
const base=@__DIR__
const priv=realpath(joinpath(base,"../.."))
const stage=joinpath(priv,"TEMP_DELETEABLE/fidelity_2d/candidate")
const web=joinpath(stage,"apps/airfoil_web")
const ref=joinpath(web,"data/references/naca0012_ladson.dat")
const ac=joinpath(priv,"validation/design_engine/ac75a.json")
const pack=joinpath(priv,"apps/airfoil_web/engineering/catalog.json")
const catalog=joinpath(priv,"apps/foil_desk/sections.json")
const executable=joinpath(priv,"Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe")
const digest=p->bytes2hex(sha256(read(p)))
const spec=[ref=>"78cd2f6aa4968e80f44cbf6c96f699bd9c6e45681d958ec528a10cf72ed23357",
  ac=>"29b7ae9fc9db78d7c665b39cd48ae80d648fa5020326a024d34df6936fe92a74",
  catalog=>"bafa11392c2d83068ebb0fc8f5e1c35948ba387a919888a8dd44883c4f38677c",
  pack=>strip(read(joinpath(dirname(pack),"catalog.sha256"),String)),
  joinpath(base,"PLAN.md")=>"3a1b32f47a31d626b1b1f7c399a28c1b5f4034f501c3f8cbeebe8cfb0e93f803",
  joinpath(base,"PROTOCOL.md")=>"548414d330f69a1ed2a49d79da0a710fa436fbdd9663747da5acf741586fd86b"]
function inputs()
    @assert all(digest(path)==expected for (path,expected) in spec)
    @assert occursin("Accepted for the scoped",read(joinpath(base,"PROTOCOL_REVIEW.md"),String))
    @assert get(ENV,"AIRFOIL_XFOIL_EXE",executable)==executable
    data=JSON3.read(read(pack))
    orig=JSON3.read(read(catalog))
    prior=JSON3.read(read(ac))
    @assert length(data.library)==length(orig)==length(prior.points)==6
    @assert data.librarySHA==prior.library==digest(catalog)
    for (i,p) in enumerate(data.library)
        @assert p.id==i==prior.points[i].id==orig[i].id
        @assert length(p.profile.x)==length(p.profile.y)==161
        @assert p.profile.x==orig[i].profile.x && p.profile.y==orig[i].profile.y
        @assert prior.points[i].fixed.ok && count(t->t.pitch==0,prior.points[i].samples)==1
    end
    files=[first.(spec);executable;joinpath.(base,["PROTOCOL_REVIEW.md","freeze.jl","measure.jl","check.sh"]);
        joinpath(stage,"tools/tests/solver_fidelity.jl");joinpath(stage,"third_party/JXfoil/Project.toml")]
    for dir in (joinpath(web,"src"),joinpath(stage,"third_party/JXfoil/src"))
        for (root,_,names) in walkdir(dir), file in names
            endswith(file,".jl") && push!(files,joinpath(root,file))
        end
    end
    join((digest(p)*" *"*replace(relpath(p,priv),'\\'=>'/')*"\n" for p in sort(unique(files))))
end
function freeze(b)
    file=joinpath(base,b*".sha256")
    @assert !ispath(file)
    write(file,inputs())
    println("Registered ",basename(file)," ",digest(file))
end
if abspath(PROGRAM_FILE)==@__FILE__
    freeze(only(ARGS))
end
