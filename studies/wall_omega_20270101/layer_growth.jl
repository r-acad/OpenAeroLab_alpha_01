include("<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/validation/wall_omega_20270101/layer.jl")
REF=solve(.02,1.02,"pin3");Uref=at(REF,1000.)
J=[(g,h) for g in (1.03,1.06,1.09,1.12,1.18) for h in (.1,.4,1.4,2.8)]
R=Vector{Any}(undef,length(J));Threads.@threads for i in eachindex(J);R[i]=[(r=solve(J[i][2],J[i][1],w);(100dcf(at(r,1000.),Uref),r.res)) for w in ("face","sub")];end
println("growth, first cell 0.1/0.4/1.4/2.8: face | sub")
for g in (1.03,1.06,1.09,1.12,1.18);q=[R[i] for i in eachindex(J) if J[i][1]==g];@printf("%.2f  ",g);for w in 1:2;for x in q;@printf("%7.2f%s",x[w][1],x[w][2]<1e-7 ? " " : "!");end;print(" | ");end;println();end
