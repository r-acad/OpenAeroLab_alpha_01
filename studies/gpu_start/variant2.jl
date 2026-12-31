# first_solve.jl also names the kernels that no package stored.  Changes first_solve.jl in place, once.
f=joinpath(@__DIR__,"first_solve.jl");s=read(f,String);a="\" stored with a package\"))\n";count(a,s)==1 || error("not once")
write(f,replace(s,a=>a*"    for c in cis;Base.object_build_id(c)===nothing && println(\"   not stored: \",first(string(c.def isa Core.MethodInstance ? c.def.specTypes : c.def.def.specTypes),230));end\n"))
