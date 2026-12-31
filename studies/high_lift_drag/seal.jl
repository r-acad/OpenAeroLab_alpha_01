include("files.jl")
kind=ARGS[1]
verifyhl("registered",ARGS[2])
if kind=="meshes"
    records=String[]
    for name in ("lab_mesh","dense_mesh")
        append!(records,[here(name*".out");treefiles(here(name))])
    end
    seal("meshes",records)
    checked=check_grids()
    println("Dense same remapped nodes as October A2-M? ",checked[2].remap==(
        "e9a5dba9b5ad50415448627a5f4501579645e8cd090e0343e58ec2b47bdd6c2b",
        "eb0527c2d071a50fefe4a78c37393de97ed62f4c70fbfa7deae7a6983b9c6ddb"))
elseif kind in ("lab","dense","panel")
    seal(kind*"_raw",[here(kind*".out");treefiles(here(kind))])
elseif kind=="admit"
    verifyhl("meshes",ARGS[3])
    verifyhl("lab_raw",ARGS[4])
    include(joinpath(labroot,"src/server.jl"))
    include("admit.jl")
    first_run=admit_new("lab")
    if isempty(first_run.checks.flags)
        @assert !ispath(here("eligible.txt"))
        write(here("eligible.txt"),join(ARGS[2:4]," "))
        seal("gate",[here("eligible.txt"),here("lab_raw.sha256")])
    else
        println("STOP before second run")
    end
else
    error(kind)
end
