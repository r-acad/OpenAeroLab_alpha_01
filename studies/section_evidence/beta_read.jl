using SHA,TOML
const root=@__DIR__
const receipt=joinpath(root,"beta_raw.sha256")
function snapshot()
    files=[@__FILE__,joinpath(root,"beta.out"),joinpath(root,"beta.sha256")]
    for m in (99,90),d in (1,2,4)
        file=joinpath(root,"beta_$(m)_$d.csv")
        append!(files,[file,file*".toml",file*".observation"])
    end
    join((bytes2hex(sha256(read(p)))*" *"*relpath(p,root)*"\n" for p in sort(files)))
end
const raw=snapshot()
@assert occursin("Madrid beta ENDED exit 0",read(joinpath(root,"pids.txt"),String))
if ARGS==["register"]
    @assert !ispath(receipt)
    write(receipt,raw)
    println("Registered ",bytes2hex(sha256(raw)))
    exit()
end
@assert raw==read(receipt,String) && only(ARGS)==bytes2hex(sha256(raw))
for m in (99,90)
    values=[TOML.parsefile(joinpath(root,"beta_$(m)_$d.csv.observation")) for d in (1,2,4)]
    for (d,v) in zip((1,2,4),values)
        println(m," ",d," ",(v["peak"],v["peak"]-last(values)["peak"],v["volume"],v["volume"]-last(values)["volume"],v["closure"]))
    end
end
@assert raw==snapshot()
