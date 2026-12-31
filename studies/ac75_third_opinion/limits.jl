# limits.jl <name>: from results/<name>_range.txt: the lift and the angle at which the lowest pressure reaches the limit (straight line between the two neighbouring runs)
using Printf
let k=0,A=NTuple{3,Float64}[],CL=(0.50,0.26,0.19,0.37,0.18,0.13)
    out()=(k==0 && return;j=findfirst(i->A[i][3]>=0>A[i+1][3],1:length(A)-1);j===nothing ? @printf("p%d not reached up to %+.3f deg (lift %+.1f %%), margin there %+.4f\n",k,A[end][1],100(A[end][2]/CL[k]-1),A[end][3]) : (t=A[j][3]/(A[j][3]-A[j+1][3]);l=A[j][2]+t*(A[j+1][2]-A[j][2]);@printf("p%d limit reached at %+.3f deg, lift %.4f (%+.1f %%)\n",k,A[j][1]+t*(A[j+1][1]-A[j][1]),l,100(l/CL[k]-1))))
    for l in eachline("results/$(ARGS[1])_range.txt");m=match(r"^p(\d)",l);m===nothing || (out();k=parse(Int,m[1]);empty!(A));m=match(r"angle (\S+)\s+lift (\S+) .*margin (\S+)",l);m===nothing || push!(A,Tuple(parse.(Float64,(m[1],m[2],m[3]))));end;out()
end
