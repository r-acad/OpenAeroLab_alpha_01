using SHA,TOML
const SAhere=@__DIR__
const SAdir=joinpath(SAhere,"results","sa")
const SAraw=joinpath(SAhere,"sa_raw.sha256")
function SACheck(name)
    for line in eachline(joinpath(SAhere,name*".sha256"))
        expected,file=split(line," *";limit=2)
        @assert bytes2hex(sha256(read(normpath(SAhere,file))))==expected file
    end
end
SACheck("sa")
SACheck("gas")
SACheck("gas_raw")
@assert occursin("Madrid sa ENDED exit 0",read(joinpath(SAhere,"pids.txt"),String))
const SAfiles=[joinpath(SAhere,"sa.out"),joinpath(SAhere,"sa.sha256"),joinpath.(SAdir,["summary.toml","surface_L1.csv","surface_L2.csv","surface_L4.csv","surface.csv"])...]
const SAdata=join((bytes2hex(sha256(read(p)))*" *"*relpath(p,SAhere)*"\n" for p in SAfiles))
if ARGS==["freeze"]
    @assert !ispath(SAraw)
    write(SAraw,SAdata)
    println("Registered ",bytes2hex(sha256(SAdata)))
    exit()
end
@assert SAdata==read(SAraw,String) && bytes2hex(sha256(SAdata))==only(ARGS)
let k=TOML.parsefile(joinpath(SAdir,"summary.toml"))["settings"]
    @assert (k["turbulence"],k["sa_comp"],k["sa_ratio"],k["sa_cb2"])==("sa",0.,3.,"source")
end
let f=joinpath(SAhere,"study.jl")
    empty!(ARGS)
    append!(ARGS,["archive",bytes2hex(sha256(read(joinpath(SAhere,"analysis.sha256"))))])
    src=first(split(read(f,String),"function main(mode)";limit=2))
    Base.include_string(Main,replace(src,"\"shear\""=>"\"sa\""),f)
end
let data=paired()
    SACheck("sa_raw")
    SACheck("sa")
    SACheck("gas_raw")
    file=joinpath(SAhere,"sa.json")
    @assert !ispath(file)
    write(file,JSON3.write(data))
    println("sa ",hashfile(file))
    for r in data.rows
        println(r.arm," ",r.level," qualified ",r.qualified," mae ",r.pressure.all.mae," peak ",r.pressure.peak.error," shock ",r.pressure.shock.error," ",r.flags)
    end
    println("Model comparison ",data.winner)
end
