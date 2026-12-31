include("freeze.jl")
reg=joinpath(base,"study2.sha256")
@assert only(ARGS)==digest(reg) && read(reg,String)==inputs()
dest=joinpath(base,"study2","sources")
@assert !ispath(dest)
saved=0
for s in eachline(reg)
    h,name=split(s," *";limit=2)
    src=normpath(priv,name)
    startswith(name,"TEMP_DELETEABLE/fidelity_2d/candidate/") || continue
    path=joinpath(dest,relpath(src,normpath(stage)))
    @assert !startswith(relpath(path,dest),"..") && !ispath(path)
    mkpath(dirname(path))
    cp(src,path)
    @assert digest(path)==h
    global saved+=1
end
println("Archived and verified ",saved," original staged sources and data")
@assert saved>40
