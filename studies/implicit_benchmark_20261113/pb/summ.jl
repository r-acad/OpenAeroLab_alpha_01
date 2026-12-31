# Summary of a job's histories: steps, Krylov iterations, time per step, and when the loads settled. Usage: julia summ.jl <results dir>
using DelimitedFiles,Printf
for l in ("L0","L1")
    f=joinpath(ARGS[1],"history_$l.csv");isfile(f)||continue
    d,h=readdlm(f,',';header=true);h=vec(h)
    col(n)=Float64.(d[:,findfirst(==(n),h)])
    cl=col("CL");cd=col("CD");w=col("wall");lin=col("lin");ss=col("step_s");out=col("outer")
    @printf("%s: %d steps, Krylov %d, %.2f s/step, %.1f ms per Krylov it, %d steps with more than one solve, final CL %.6f CD %.6f\n",l,length(cl),sum(lin),sum(ss)/length(ss),1e3sum(ss)/sum(lin),count(>(1),out),cl[end],cd[end])
    for tol in (1e-2,1e-3,3e-4,1e-4)
        k=findfirst(i->all(abs.(cl[i:end].-cl[end]).<=tol*abs(cl[end]))&&all(abs.(cd[i:end].-cd[end]).<=tol*abs(cd[end])),eachindex(cl))
        @printf("   CL and CD within %.0e of the level's last values from step %d (%.0f s into the level)\n",tol,k,w[k])
    end
end
