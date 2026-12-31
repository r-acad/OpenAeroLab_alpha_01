# The free-transition runs against the tunnel's twelve points (Ladson, NASA TM 4074, Table I).   free_read.jl <run file>...
using Printf
T=Dict("2.00e6"=>[(0.0,.0062,0.0),(10.15,.0135,1.045),(15.25,.0291,1.408)],"3.94e6"=>[(-.04,.00659,-.0033),(10.02,.00934,1.0629),(15.14,.02045,1.4844)],"5.97e6"=>[(.05,.0065,.004),(10.18,.0105,1.088),(15.2,.0187,1.528)],"8.86e6"=>[(-.1,.0063,-.005),(10.3,.0098,1.115),(15.12,.0168,1.543)])
println("Re       angle  tunnel CL, CD      turbulent everywhere: CL, CD (error)          predicted transition: CL, CD (error)")
for f in ARGS
    re=match(r"flow_(.*)\.txt",f)[1];rows=[(m=match(r"^alpha\s+(\S+) nose (\S+)\s+(\S+)\s+\d+ steps.*?CL (\S+) CD (\S+)",l);m) for l in eachline(f) if startswith(l,"alpha")]
    for (a,cd,cl) in T[re]
        q=[r for r in rows if abs(parse(Float64,r[1])-a)<=0.051];s(r)=@sprintf("%-10s %7.4f %8.5f (%+.4f, %+6.1f%%)",r[3],parse(Float64,r[4]),parse(Float64,r[5]),parse(Float64,r[4])-cl,100(parse(Float64,r[5])/cd-1))
        t=[r for r in q if r[2]=="0.0/0.0"];p=[r for r in q if r[2]!="0.0/0.0"];@printf("%-8s %5.2f  %7.4f %7.5f   %s   %s\n",re,a,cl,cd,isempty(t) ? rpad("-",48) : s(t[1]),isempty(p) ? "-" : s(p[1]))
    end
end
