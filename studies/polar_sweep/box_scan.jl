# functions of the solver whose local variables are shared with an inner function and reassigned (Core.Box): slow, and seldom meant
#   julia --project=<solver>/src/pbcav box_scan.jl <solver>
filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"..","..","apps","airfoil_web","src","lowspeed_native_loader.jl"));const P=AirfoilLowSpeedNative.load_native(ARGS[1]).native
isbox(x)=x isa Expr && (any(isbox,x.args) || x.head===:call && length(x.args)>=1 && (x.args[1]===GlobalRef(Core,:Box) || x.args[1]===Core.Box))|| (x isa Expr && x.head===:new && any(a->a===GlobalRef(Core,:Box)||a===Core.Box,x.args))
seen=Set{Any}();mods=Module[];walk(M)=(M in mods && return;push!(mods,M);for n in names(M;all=true);isdefined(M,n) || continue;x=getglobal(M,n);x isa Module && x!==M && parentmodule(x)===M && walk(x);end);walk(P)
for M in mods,n in names(M;all=true)
    isdefined(M,n) || continue;f=getglobal(M,n);f isa Function || continue
    for m in methods(f)
        (m in seen || !(m.module in mods)) && continue;push!(seen,m)
        c=try Base.uncompressed_ir(m) catch;continue end
        k=[i for (i,x) in enumerate(c.code) if isbox(x) || (x isa Expr && x.head===:(=) && isbox(x.args[2]))]
        isempty(k) || println(basename(string(m.file)),":",m.line,"  ",m.name,"  boxes ",length(k),"  ",join(unique(string(c.slotnames[x.args[1].id]) for x in c.code[k] if x isa Expr && x.head===:(=) && x.args[1] isa Core.SlotNumber),", "))
    end
end
println(length(seen)," methods in ",length(mods)," modules")
