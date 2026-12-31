# same_angle.jl: each settled run (read.jl) beside the hydrofoil solver AT THE SAME INCIDENCE, from its five pitch settings (stage B, incompressible limit; straight lines in lift, parabolas through the three nearest settings in pressure)
using Printf
L=split.(readlines("../cav_newton_20261122/ac75f/after/b_tf2/it42/summary.csv"),','); c(n)=findfirst(==(n),L[1]); T=Dict{Int,Vector{NTuple{4,Float64}}}()
for q in L[2:end]; push!(get!(T,parse(Int,q[1][2:end]),[]),Tuple(parse.(Float64,(q[c("incidence")],q[c("CL")],q[c("hard")],q[c("CD")])))); end
par(v,x,k)=(w=sort(v;by=q->abs(q[1]-x))[1:3]; sum(w[i][k]*prod((x-w[j][1])/(w[i][1]-w[j][1]) for j in 1:3 if j!=i) for i in 1:3))
println("point set    incidence | lift here  hydrofoil  ratio | lowest cp here  hydrofoil  difference | drag here  hydrofoil")
for l in eachline(`$(Base.julia_cmd()) --startup-file=no read.jl`)
    m=match(r"^p(\d) (\S+)\s+STEADY\s+incidence\s+(\S+) lift (\S+) \(target (\S+)\) drag (\S+) lowest cp (\S+) at (\S+)",l); m===nothing && continue
    k=parse(Int,m[1]); a,cl,_,cd,cp=parse.(Float64,(m[3],m[4],m[5],m[6],m[7])); lo,hi=extrema(first.(T[k])); out=lo<=a<=hi ? "" : "  (outside its settings: extrapolated)"
    @printf("p%d    %-5s %8.4f  | %.5f  %.5f  %.4f | %8.4f  %8.4f  %+.4f | %.6f  %.6f%s\n",k,m[2],a,cl,par(T[k],a,2),cl/par(T[k],a,2),cp,par(T[k],a,3),cp-par(T[k],a,3),cd,par(T[k],a,4),out)
end
