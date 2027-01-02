# read_family.jl [test | case ...] : orders, extrapolated values and uncertainties of PLAN.md from results/<case>.log (rules R1 and R3; the margins of R2 in read_margin.jl)
using Printf
const CELLS=Dict("c"=>56212,"m"=>127232,"f"=>287616,"x"=>645120);const Q=["CL","CD","CDp","CDf","CM","cpmin_up","cpmin_lo","tr_up","tr_lo"]
function runs(n);D=Dict{String,Dict{String,Float64}}();S=Dict{String,String}();f=joinpath(@__DIR__,"results",n*".log");isfile(f) || return D,S
    for l in eachline(f);m=match(r"^CASE \S+ level (\S+) cells \d+ (\S+)\s+\d+ steps\s+\S+ s  CL (\S+) CD (\S+) CDp (\S+) CDf (\S+) CM (\S+)  cpmin_up (\S+) at \S+ cpmin_lo (\S+) at \S+  tr ([0-9.NaN]+)/([0-9.NaN]+)",l);m===nothing && continue;S[m[1]]=m[2];D[m[1]]=Dict(Q[k]=>parse(Float64,m[k+2]) for k in 1:9);end;D,S;end
"Procedure A of the standard on three values, coarse to fine, with the mesh sizes h (fine = 1): order, extrapolated value, uncertainty of the MIDDLE value, class."
function gci(a,b,c,h)                                                            # a coarse, b middle (delivered), c fine
    r32,r21=h[1]/h[2],h[2]/h[3];e32,e21=a-b,b-c;max(abs(e32),abs(e21))<1e-12 && return (p=NaN,ext=c,U=0.,class="equal");e21==0 && return (p=NaN,ext=c,U=3abs(e32),class="no order")
    e32/e21<0 && return (p=NaN,ext=NaN,U=1.25*(maximum((a,b,c))-minimum((a,b,c)))/2,class="oscillating")
    p=2.;for _ in 1:200;q=log((r21^p-1)/(r32^p-1));pn=(log(e32/e21)+q)/log(r21);abs(pn-p)<1e-10 && (p=pn;break);p=.5p+.5pn;end
    ext=c+(c-b)/(r21^p-1);0.5<=p<=2.1 ? (p=p,ext=ext,U=1.25abs(b-ext),class="monotonic") : (p=p,ext=ext,U=3abs(b-c),class=p>0 ? "order outside 0.5-2.1" : "divergent")
end
limit(q,v)=q in ("CD","CDp","CDf") ? 1e-4 : q=="CL" ? .002abs(v) : q=="CM" ? (abs(v)>.05 ? .01abs(v) : 5e-4) : startswith(q,"cpmin") ? .01abs(v) : .01
h3(v)=[sqrt(CELLS["f"]/CELLS[l]) for l in v]
if get(ARGS,1,"")=="test"                                                          # known answers: f = 1 + C h^p
    for p in (1.,1.6,2.);h=h3(["c","m","f"]);v=1 .+.03 .*h.^p;g=gci(v...,h);@printf("p %.1f -> %.4f, limit value 1 -> %.6f, U of the middle %.5f (1.25 x its error %.5f) %s\n",p,g.p,g.ext,g.U,1.25*(v[2]-1),g.class);end
    println(gci(1.02,1.00,1.01,h3(["c","m","f"])));println(gci(1.0,1.1,1.25,h3(["c","m","f"])));exit()
end
for n in (isempty(ARGS) ? ["N4","N4g","H3","H5","H1","H2"] : ARGS)
    D,S=runs(n);all(haskey(D,l) for l in ("c","m","f")) || (println(n,": levels ",sort(collect(keys(D)))," only");continue);X,_=runs(n*"x");haskey(X,"x") && (D["x"]=X["x"])
    println("\n",n,"  (",join(("$l $(S[l])" for l in ("s","c","m","f") if haskey(S,l)),", "),")");@printf("%-9s %12s %12s %12s %12s %12s | %6s %12s %10s %10s  %s\n","","Standard","c 56k","m 127k Fine","f 288k","x 645k","order","limit","U(m)","allowed","")
    for q in Q;v=[D[l][q] for l in ("c","m","f")];any(isnan,v) && continue;g=gci(v...,h3(["c","m","f"]));u=q in ("CD","CDp","CDf") ? 1e4 : 1.;z(l)=haskey(D,l) ? @sprintf("%12.5f",u*D[l][q]) : " "^12
        @printf("%-9s %s %s %s %s %s | %6.2f %12.5f %10.5f %10.5f  %s, %s%s\n",q*(u>1 ? " ct" : ""),z("s"),z("c"),z("m"),z("f"),z("x"),g.p,u*g.ext,u*g.U,u*limit(q,v[2]),g.class,g.U<=limit(q,v[2]) && g.class!="order outside 0.5-2.1" && g.class!="divergent" ? "MET" : "NOT MET",haskey(D,"x") && !isnan(g.ext) ? @sprintf("; x predicted %.5f",u*(g.ext+(v[3]-g.ext)*(sqrt(CELLS["f"]/CELLS["x"]))^g.p)) : "");end
    if haskey(D,"s");@printf("Standard against the limit value: lift %+.2f %%, drag %+.2f %%;  Fine: lift %+.2f %%, drag %+.2f %%\n",(100*(D[l][q]/gci((D[k][q] for k in ("c","m","f"))...,h3(["c","m","f"])).ext-1) for l in ("s","m") for q in ("CL","CD"))...);end
    for (t,w) in (("wall","first cell halved"),("edge","edge interval / 3"),("tight2","limits / 50"));Y,T=runs(n*t);haskey(Y,"m") || continue;y,m=Y["m"],D["m"];dl,dd=100*(y["CL"]/m["CL"]-1),1e4*(y["CD"]-m["CD"]);@printf("%-20s %s lift %+.4f %%, drag %+.4f counts, lowest pressure %+.2f %%, moment %+.6f  %s\n",w,T["m"],dl,dd,100*(y["cpmin_up"]/m["cpmin_up"]-1),y["CM"]-m["CM"],abs(dl)<=.2 && abs(dd)<=1 ? "MET" : "NOT MET");end
end
