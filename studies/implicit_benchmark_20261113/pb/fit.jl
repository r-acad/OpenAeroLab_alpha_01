# Fit step seconds = a + b * Krylov iterations for each level of a job (steps with one solve, after the first). Usage: julia fit.jl <results dir>
using DelimitedFiles,Printf,Statistics
for l in ("L0","L1")
    f=joinpath(ARGS[1],"history_$l.csv");isfile(f)||continue
    d,h=readdlm(f,',';header=true);h=vec(h);col(n)=Float64.(d[:,findfirst(==(n),h)])
    lin=col("lin");ss=col("step_s");out=col("outer");k=[i for i in 2:length(lin) if out[i]==1]
    A=[ones(length(k)) lin[k]];c=A\ss[k]
    @printf("%s: step seconds = %.3f + %.2f ms x Krylov iterations (%d steps; Krylov range %d to %d)\n",l,c[1],1e3c[2],length(k),minimum(lin[k]),maximum(lin[k]))
    cd=col("CD");cl=col("CL");n=length(cd)
    println("   CD at steps 1,5,10,20,40,80,end: ",[round(cd[min(i,n)];sigdigits=5) for i in (1,5,10,20,40,80,n)])
    println("   CL at steps 1,5,10,20,40,80,end: ",[round(cl[min(i,n)];sigdigits=6) for i in (1,5,10,20,40,80,n)])
end
