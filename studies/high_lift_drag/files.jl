using SHA,TOML
const hl=@__DIR__
const private_tree=realpath(joinpath(hl,"../.."))
const public_tree=realpath(joinpath(private_tree,"../01_PUBLIC_PROJECT_REPOSITORY"))
const labroot=joinpath(public_tree,"apps/airfoil_web")
const pbsnap=joinpath(public_tree,"solvers/pbcav_s1030")
const hlfoil=joinpath(pbsnap,"tools/naca0012_tmr_sharp_app1201.dat")
const ladfile=joinpath(labroot,"data/references/naca0012_ladson.dat")
const exehl=joinpath(private_tree,"Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe")
const docroot=joinpath(private_tree,"memory/project_docs")
const olda2=joinpath(docroot,"_records/2026-10-23_a2")
const published=joinpath(olda2,"reading_amend3/a2_reading_amend3.toml")
const oldruns=["9557337d-802e-4285-9ad6-f8d0ca6ae61f","6d4faba9-defc-4b81-8ae4-c8242c51d615"]
const grids=("lab","dense")
const angles=(10,12,14,16)
here(t...)=joinpath(hl,t...)
digesthl(f)=bytes2hex(open(sha256,f))
function olddirs(i)
    p=joinpath(private_tree,"results/airfoil_runs",oldruns[i],"lowspeed")
    dirs=filter(isdir,readdir(p;join=true))
    @assert length(dirs)==i+3
    dirs
end
function treefiles(dir)
    [joinpath(d,f) for (d,_,files) in walkdir(dir) for f in files]
end
function seal(name,files)
    p=here(name*".sha256")
    @assert !ispath(p) && !isempty(files)
    entries=join((digesthl(f)*" *"*replace(relpath(f,hl),'\\'=>'/')*"\n" for f in sort(unique(files))))
    write(p,entries)
    println(name," ",length(readlines(p))," files ",digesthl(p))
end
function verifyhl(name,expected)
    p=here(name*".sha256")
    @assert digesthl(p)==expected name
    for line in eachline(p)
        sha,f=split(line," *";limit=2)
        @assert digesthl(normpath(hl,f))==sha f
    end
end
function check_grids()
    data=map(grids) do g
        t=TOML.parsefile(here(g*"_mesh","mesh_result.toml"))
        @assert isempty(t["mesh_gate_failures"]) && t["mesh_cells"]==(g=="lab" ? 73728 : 127232)
        hashes=meshkeys(t,here(g*"_mesh.out"))
        println(g," ",t["mesh_audit_line"],"\n",hashes)
        hashes
    end
    @assert data[1].remap!=data[2].remap && data[1].gen!=data[2].gen
    data
end
function meshkeys(t,path)
    lines=readlines(path)
    function gethash(key)
        line=only(filter(x->occursin(key,x),lines))
        Tuple(String.(match(r"x_sha256=([a-f0-9]{64}) y_sha256=([a-f0-9]{64})",line).captures))
    end
    gen=gethash("MESH COORDINATE RECEIPT:")
    @assert gen==(t["mesh_x_sha256"],t["mesh_y_sha256"])
    (;gen,remap=gethash("PB MESH REMAP:"))
end
