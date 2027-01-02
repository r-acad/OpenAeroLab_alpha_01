using Printf
c=ARGS[1];rows=Dict(l=>[parse.(Float64,split(q,",")) for q in readlines(joinpath(@__DIR__,"results",c,l*".surface.csv"))[2:end]] for l in ("s","c","m","f"))
println("wall interval in % of the chord, upper side then lower side, at x =");xs=[.0002,.001,.003,.01,.02,.05,.1,.2,.35,.5,.65,.8,.9,.97,.995];print("          ");foreach(x->@printf("%8.4f",x),xs);println()
for up in (true,false),l in ("s","c","m","f");R=rows[l];i0=argmin([r[3] for r in R]);S=up ? R[i0:end] : R[1:i0];@printf("%s %s   ",up ? "upper" : "lower",l);for x in xs;@printf("%8.3f",100*S[argmin([abs(r[3]-x) for r in S])][5]);end;println();end
for l in ("s","c","m","f");R=rows[l];i=argmax([r[6] for r in R]);@printf("%s stagnation: cp %.5f at x %.5f y %.5f\n",l,R[i][6],R[i][3],R[i][4]);end
