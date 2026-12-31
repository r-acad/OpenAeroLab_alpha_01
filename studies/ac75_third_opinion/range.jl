# range.jl <name> cases <point>: the four incidences of the range check (file frame) as run.sh wants them: lift -2 %, +2 %, and 0.25 deg either side of the required lift
# range.jl <name> read: the table: lowest pressure over each point's range, the margin at lift -2 % and +2 %, the angles and lifts at which the limit is reached, the finer meshes
using Printf
const NAME=ARGS[1]; const CLT=(0.50,0.26,0.19,0.37,0.18,0.13); const SIG=(0.52,0.38,0.33,0.44,0.33,0.32); const REF=(3.5e6,5.0e6,6.0e6,4.0e6,6.0e6,8.0e6)
F=[parse.(Float64,split(l,',')) for l in readlines(joinpath("sections",NAME,"frame.csv"))[2:end]]
let s=read("read.jl",String); a=first(findfirst("function minima(f)",s)); b=first(findfirst("runs=Dict",s)); include_string(Main,s[a:b-1]); end
function runs(re,k); v=[]
    for f in sort(filter(f->occursin(re,f),readdir("results"))),l in eachline(joinpath("results",f))
        m=match(r"^CASE alpha\s+(\S+) Re \S+ ncrit \S+(?: \S+/\S+)?\s+(\S+)\s+\d+ steps\s+\S+ s\s+CL (\S+) CD (\S+)",l); m===nothing && continue; d=joinpath("results",f[1:end-4]); cl=parse(Float64,m[3])
        for q in filter(q->startswith(q,"surface"),readdir(d)); al=parse(Float64,split(q,'_')[2]); abs(round(al;digits=2)-parse(Float64,m[1]))<.0051 || continue
            any(x->x.al==al && x.f==f,v) || (push!(v,(;f,al,st=m[2],cl=cl*F[k][2],cd=parse(Float64,m[4])*F[k][2],minima(joinpath(d,q))...)); break); end
    end; v; end
fine(k)=sort(filter(q->q.st=="STEADY",runs(Regex("^$(NAME)_p$(k)_\\d+\\.txt\$"),k));by=q->abs(q.cl-CLT[k]))
if ARGS[2]=="cases"
    k=parse(Int,ARGS[3]);v=fine(k);s=length(v)>1 ? (v[2].cl-v[1].cl)/(v[2].al-v[1].al) : .107;a0=v[1].al+(CLT[k]-v[1].cl)/s;d=.02CLT[k]/s
    println(join([@sprintf("%.6f:%.4fe6:0:0.01/0.01",a,REF[k]*F[k][2]/1e6) for a in (a0-d,a0+d,a0-.25,a0+.25)],','));exit()
end
at(v,x,f,g)=(w=sort(v;by=f);i=clamp(searchsortedlast(f.(w),x),1,length(w)-1);t=(x-f(w[i]))/(f(w[i+1])-f(w[i]));g(w[i])+t*(g(w[i+1])-g(w[i])))
for k in 1:6
    v=vcat(fine(k),filter(q->q.st=="STEADY",runs(Regex("^$(NAME)r_p$(k)\\.txt\$"),k)));sort!(v;by=q->q.al);isempty(v) && continue;c=q->q.cl;m=q->q.all[1]+SIG[k]
    @printf("p%d required lift %.2f, limit %.2f: margin at lift -2 %% %+.4f, required %+.4f, +2 %% %+.4f\n",k,CLT[k],-SIG[k],at(v,.98CLT[k],c,m),at(v,CLT[k],c,m),at(v,1.02CLT[k],c,m))
    a0=at(v,CLT[k],c,q->q.al);for q in v;@printf("     angle %+7.4f  lift %.5f (%+5.1f %%)  drag %.6f  lowest cp %.4f at x %.3f  margin %+.4f  (nose %.4f hinge %.4f lower %.4f)\n",q.al-a0,q.cl,100(q.cl/CLT[k]-1),q.cd,q.all[1],q.all[2],m(q),q.nose[1],q.hinge[1],q.lower[1]);end
    for t in ("xt","xn"),q in runs(Regex("^$(NAME)$(t)_p$(k)\\.txt\$"),k);@printf("     finer mesh %s %s: lift %+.5f, drag %+.6f, lowest cp %+.4f against Fine at the same angle; margin %+.4f\n",t,q.st,q.cl-at(v,q.al,x->x.al,c),q.cd-at(v,q.al,x->x.al,x->x.cd),m(q)-at(v,q.al,x->x.al,m),m(q));end
end
