# read_design.jl <name>: the runs of check_design.sh for one design (results/<name>_p<k>_<i>.txt, sections/<name>/frame.csv): lift, drag, lowest pressures at the required lift
#   read_design.jl <name> next <point> <first guess, file frame>: the next incidence in the file's frame, or "done" when a run lies within 0.0005 of the lift
using Printf
const NAME=ARGS[1]; const CLT=(0.50,0.26,0.19,0.37,0.18,0.13); const SIG=(0.52,0.38,0.33,0.44,0.33,0.32)
F=[parse.(Float64,split(l,',')) for l in readlines(joinpath("sections",NAME,"frame.csv"))[2:end]]
let s=read("read.jl",String); a=first(findfirst("function minima(f)",s)); b=first(findfirst("runs=Dict",s)); include_string(Main,s[a:b-1]); end      # read.jl's own reading of a wall file
function runs(k); v=[]
    for f in sort(filter(f->occursin(Regex("^$(NAME)_p$(k)_\\d+\\.txt\$"),f),readdir("results"))),l in eachline(joinpath("results",f))
        m=match(r"^CASE alpha\s+(\S+) Re \S+ ncrit \S+(?: \S+/\S+)?\s+(\S+)\s+\d+ steps\s+\S+ s\s+CL (\S+) CD (\S+)",l); m===nothing && continue; d=joinpath("results",f[1:end-4])
        q=only(filter(q->startswith(q,"surface"),readdir(d))); al=parse(Float64,split(q,'_')[2]); push!(v,(;al,st=m[2],cl=parse(Float64,m[3])*F[k][2],cd=parse(Float64,m[4])*F[k][2],minima(joinpath(d,q))...))
    end; sort(v;by=q->abs(q.cl-CLT[k])); end
if length(ARGS)>1; k=parse(Int,ARGS[3]); v=filter(q->q.st=="STEADY",runs(k))
    isempty(v) ? println(ARGS[4]) : abs(v[1].cl-CLT[k])<=5e-4 ? println("done") : (s=length(v)>1 ? (v[2].cl-v[1].cl)/(v[2].al-v[1].al) : 0.1026; @printf("%.6f\n",v[1].al+(CLT[k]-v[1].cl)/s)); exit(); end
println("point outcome  incidence  lift (required)  drag      lowest cp (where)   limit   margin | nose     hinge    lower")
for k in 1:6,q in runs(k)[1:min(end,1)]
    @printf("p%d    %-8s %8.4f  %.5f (%.2f)  %.6f  %.4f (%.3f)  %.2f  %+.4f | %.4f  %.4f  %.4f\n",k,q.st,q.al-F[k][3],q.cl,CLT[k],q.cd,q.all[1],q.all[2],-SIG[k],q.all[1]+SIG[k],q.nose[1],q.hinge[1],q.lower[1])
end
