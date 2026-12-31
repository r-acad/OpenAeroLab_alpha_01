# first_solve.jl's third mode: the solver package's GPU variant.  Changes first_solve.jl in place, once.
f=joinpath(@__DIR__,"first_solve.jl");s=read(f,String);rep(a,b)=(count(a,s)==1 || error("not once: ",first(a,50));global s=replace(s,a=>b))
rep("MODE==\"cache\" && push!(LOAD_PATH,joinpath(@__DIR__,\"gpucache\"))\n","MODE==\"cache\" && push!(LOAD_PATH,joinpath(@__DIR__,\"gpucache\"));MODE==\"variant\" && push!(LOAD_PATH,joinpath(@__DIR__,\"prefs\"))\n")
rep("const N=Base.require(","const EARLY=MODE==\"variant\" ? AirfoilGPULock.acquire!(\"GPU start test, preparation\") : nothing\nconst N=Base.require(")
rep("const HELD=AirfoilGPULock.acquire!(\"GPU start test\")","const HELD=EARLY===nothing ? AirfoilGPULock.acquire!(\"GPU start test\") : EARLY")
rep("    att=if MODE==\"cache\";","    att=if MODE==\"variant\";()->Base.invokelatest(N.attach_graphs!) elseif MODE==\"cache\";")
rep("finally\n","    cis=[k[1] for k in keys(Base.invokelatest(CUDA.compiler_cache,Base.invokelatest(CUDA.context))) if k[1] isa Core.CodeInstance];note(string(length(cis),\" kernels, \",count(c->Base.object_build_id(c)!==nothing,cis),\" stored with a package\"))\nfinally\n")
write(f,s)
