# cases.jl : the runs of PLAN.md's T1 to T3 from the stored requests of the design judge, picked by rule (T2, T3: evenly spaced in the list sorted by file and angle), and the requests for the repaired solver
#   -> cases.toml (what each run gave before) and requests/<name>.toml with one line per batch in requests/list.txt: name, input, wall cap
using TOML; const V=normpath(joinpath(@__DIR__,"..")); const D=joinpath(V,"laminar_design_20261226"); sl(x)=replace(abspath(x),'\\'=>'/')
const FINE=sl(joinpath(V,"ac75_third_opinion","fine.toml")); s=read(joinpath(D,"judge.jl"),String); const LOOP=sl(joinpath(D,eval(Meta.parse(match(r"const INPUT = replace\(abspath\((joinpath\([^)]*\))\)",s)[1]))))
R=[]
for (d,_,fs) in walkdir(joinpath(D,"results")), f in sort(fs); startswith(f,"request_")&&endswith(f,".toml")||continue; lg=joinpath(d,replace(f,".toml"=>".log")); isfile(lg)||continue; q=TOML.parsefile(joinpath(d,f)); L=readlines(lg)
    for i in eachindex(L); m=match(r"^CASE alpha\s+(\S+) Re (\S+) ncrit (\S+)\s+(\S+)\s+(\d+) steps\s+(\S+) s.*CL (\S+) CD (\S+)",L[i]); m===nothing&&continue
        k=findfirst(c->abs(parse(Float64,c["alpha"])-parse(Float64,m[1]))<1e-6&&string(c["ncrit"])==m[3]&&!haskey(c,"trip"),q["case"]); k===nothing&&continue; c=q["case"][k]; isfile(c["out"])&&isfile(c["foil"])||continue; o=TOML.parsefile(c["out"]); haskey(o,"transition")||continue
        P=[parse(Int,split(p,':')[1]) for p in split(get(L,i+2,"")) if occursin(r"^\d+:",p)]; late=count(j->P[j]-P[j-1]>25,2:length(P)); hash=split(basename(c["out"]),'_')[2]; abs(o["cd"]-parse(Float64,m[8]))<1e-6 || continue
        push!(R,(; key=join([basename(c["foil"]),hash,c["alpha"],c["ncrit"]],'|'),foil=c["foil"],alpha=c["alpha"],re=c["re"],nc=c["ncrit"],hash,out=m[4],steps=parse(Int,m[5]),wall=parse(Float64,m[6]),cd=o["cd"],cl=o["cl"],late,t=o["transition"])); end; end
R=unique(r->r.key,R); H=Dict(h=>count(r->r.hash==h,R) for h in unique(r.hash for r in R)); println(length(R)," distinct cases, by input ",H)
fineh=("ffec3a1fd07f","eaaa22437511"); sel(v,n)=isempty(v) ? v : v[unique(round.(Int,range(1,length(v),n)))]
bad=filter(r->r.out!="STEADY",R); ok(h,g)=filter(r->r.out=="STEADY"&&(r.hash in fineh)==h&&g(r),R)
S=vcat([(; set="T1",r) for r in bad],[(; set="T2",r) for h in (true,false) for r in sel(ok(h,r->r.late==0),2)],[(; set="T3",r) for h in (true,false) for r in vcat(sel(ok(h,r->r.late>=2),3),sel(ok(h,r->r.late==1),3))])
mkpath(joinpath(@__DIR__,"requests")); mkpath(joinpath(@__DIR__,"results","runs")); names_=Dict{String,Any}(); B=Dict{Any,Vector{Any}}()
for (i,x) in enumerate(S); r=x.r; n="$(x.set)_$(lpad(i,2,'0'))_a$(r.alpha)_n$(r.nc)"; f=r.hash in fineh; names_[n]=Dict("set"=>x.set,"fine"=>f,"foil"=>basename(r.foil),"alpha"=>r.alpha,"ncrit"=>r.nc,"re"=>r.re,"outcome"=>r.out,"steps"=>r.steps,"seconds"=>r.wall,"cd"=>r.cd,"cl"=>r.cl,"late"=>r.late,"transition"=>r.t)
    w=x.set=="T1" ? (r.wall>800 ? 900 : f ? 500 : 300) : f ? 700 : 400; push!(get!(B,(x.set,f,w),[]),Dict("foil"=>sl(r.foil),"alpha"=>r.alpha,"re"=>r.re,"ncrit"=>r.nc,"out"=>sl(joinpath(@__DIR__,"results","runs",n*".toml")))); end
open(io->TOML.print(io,names_),joinpath(@__DIR__,"cases.toml"),"w")
open(joinpath(@__DIR__,"requests","list.txt"),"w") do io; for k in sort(collect(keys(B))), (j,b) in enumerate(Iterators.partition(B[k],k[2] ? 2 : 4)); n="$(k[1])_$(k[2] ? "fine" : "loop")_$(k[3])_$j"; open(g->TOML.print(g,Dict("case"=>collect(b))),joinpath(@__DIR__,"requests",n*".toml"),"w"); println(io,n," ",k[2] ? FINE : LOOP," ",k[3]); end; end
for x in S; r=x.r; println(x.set," ",r.hash in fineh ? "Fine" : "loop"," a ",r.alpha," N ",r.nc," Re ",r.re," ",r.out," ",r.steps," steps, late ",r.late,"  CD ",round(1e4r.cd,digits=3)," ",basename(r.foil)); end; println(read(joinpath(@__DIR__,"requests","list.txt"),String))
