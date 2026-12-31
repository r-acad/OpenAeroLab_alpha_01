# Blocks and fields of saved C+H solutions for plot_ch.jl:   julia --project=pbcav/src/pbcav export_ch.jl <tag> <ch:case> steady out=<file.jls> states=<alpha>:<state.jls>,...
const OUTF=let a=only(x for x in ARGS if startswith(x,"out="));filter!(!=(a),ARGS);a[5:end];end
const STS=let a=only(x for x in ARGS if startswith(x,"states="));filter!(!=(a),ARGS);[(q=split(s,'@');(parse(Float64,q[1]),String(q[2]))) for s in split(a[8:end],',')];end
include("setup.jl")
function go()
    L=build_levels(1)[1];m=L.m;b=L.b;blk=Array(m.cblk);ci=Array(m.ci);cj=Array(m.cj);nc=m.nc;runs=[]
    grid(v)=(C=zeros(b.NI,b.NJ);S=zeros(b.NIs,b.NS);for c in 1:nc;(blk[c]==0 ? C : S)[ci[c]+(minimum(ci)==0),cj[c]+(minimum(cj)==0)]=v[c];end;(C,S))
    for (al,f) in STS
        s=open(deserialize,f);t=TOML.parsefile(joinpath(dirname(f),"summary.toml"));t["alpha"]==al || error("$f is at $(t["alpha"])")
        for q in P.STATE_FIELDS;copyto!(getfield(L.st,q),reshape(s[string(q)],size(getfield(L.st,q))));end
        g(q)=grid(Array(P.lev(getfield(L.st,q),2)))
        push!(runs,Dict("alpha"=>al,"u"=>g(:ux),"v"=>g(:uy),"p"=>g(:p),"mut"=>g(:mut),"CL"=>t["CL"],"CD"=>t["CD"],"outcome"=>t["outcome"],"wall"=>t["wall_with_levels"],"steps"=>t["steps"],"steady"=>t["steady"]))
        println(al," ",t["outcome"]," CL ",t["CL"]," CD ",t["CD"])
    end
    cut=PLAN===nothing ? nothing : [(string(c.dir),c.line,c.lo,c.hi) for c in PLAN.cuts]
    open(io->serialize(io,Dict("X"=>b.X,"Y"=>b.Y,"Xs"=>b.Xs,"Ys"=>b.Ys,"NIW"=>b.NIW,"NIF"=>b.NIF,"nc"=>nc,"mu"=>L.cfg.mu,"flap"=>cut,"runs"=>runs)),OUTF,"w");println(size(b.X),size(b.Xs)," flap ",cut)
end
Base.invokelatest(go)
