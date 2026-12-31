# clauses.jl: the clauses (a) to (d) of STUDY_LOG section 4, computed from flow_1.out and flow_c*.out as far as the runs are there; no judgement is typed in by hand
using Printf
R=Dict{Tuple{String,Float64,String,Int},Any}()
for f in vcat("flow_1.out",filter(f->occursin(r"^flow_c\d+\.out$",f),readdir("."))),l in eachline(f)
    m=match(r"^CASE (\S+)\s+alpha\s+(\S+) (\S+)\s+level (\d) cells \d+ (\S+)\s+(\d+) steps\s+(\S+) s\s+CL (\S+) CD (\S+) CDp \S+ CDf \S+ CM \S+\s+lowest Cp (\S+)",l);m===nothing && continue;m[5]=="INCOMPLETE" && (println("left out, stopped by the time limit: ",f,"  ",m[1]," at ",m[2]," deg, ",m[3],", level ",m[4]);continue)
    R[(String(m[1]),parse(Float64,m[2]),String(m[3]),parse(Int,m[4]))]=(;st=m[5],t=parse(Float64,m[7]),cl=parse(Float64,m[8]),cd=parse(Float64,m[9]),cp=parse(Float64,m[10]),f)
end
new=sort([(k,v) for (k,v) in R if k[3]=="new"];by=x->string(x[1]));println("(a) new runs steady: ",count(x->x[2].st=="STEADY",new)," of ",length(new)," read (9 planned)");ok=0;n=0
for (s,a) in (("2412",2.),("2412",8.),("0006",4.),("4412",10.))
    g(m,l)=get(R,(s,a,m,l),nothing);o1,o2,n1,n2=g("old",1),g("old",2),g("new",1),g("new",2)
    @printf("%s at %g deg\n",s,a)
    n1!==nothing && o1!==nothing && @printf("   (d) time on Standard: new %.0f s, old %.0f s, ratio %.2f (limit 1.3) %s\n",n1.t,o1.t,n1.t/o1.t,n1.t/o1.t<=1.3 ? "met" : "FAILED")
    n2!==nothing && o2!==nothing && @printf("   (c) drag on Fine: new %.6f, old %.6f, %+.2f %% (limit 1 %%) %s;  lowest Cp new %.4f old %.4f\n",n2.cd,o2.cd,100(n2.cd/o2.cd-1),abs(n2.cd/o2.cd-1)<=.01 ? "met" : s=="0006" ? "excepted" : "FAILED",n2.cp,o2.cp)
    any(isnothing,(o1,o2,n1,n2)) && (println("   (b) waits for runs");continue)
    dn,d0=abs(n2.cd-n1.cd)/n2.cd,abs(o2.cd-o1.cd)/o2.cd;small=max(dn,d0)<.001;b=small || dn<d0;w=small || dn<=1.2d0;global n+=1;global ok+=b
    @printf("   (b) Standard to Fine: new %.2f %%, old %.2f %%, ratio %.2f: %s, %s 1.2;  lowest Cp new %+.4f old %+.4f\n",100dn,100d0,dn/d0,b ? "smaller" : "NOT smaller",w ? "within" : "OVER",n2.cp-n1.cp,o2.cp-o1.cp)
end
println("(b) smaller in $ok of $n read (3 of 4 asked)")
