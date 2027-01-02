# layer_pin2.jl : layer.jl's layer with the transonic solver's way (the two cells next to the wall hold 6 nu/(beta1 d^2)) beside the low-speed and hydrofoil solvers' ("face") and the cure ("sub")
include(joinpath(@__DIR__,"layer.jl"))
REF=solve(.02,1.02,"pin3");Y0=1000.;Uref=at(REF,Y0)
ways=["face","pin1","pin2","pin3","sub"];println("change of friction in per cent; first cell's height in wall units");@printf("%-8s","h1+");foreach(w->@printf("%9s",w),ways);println()
for g in (1.12,1.2), h1 in (.1,.2,.4,.8,1.,1.4,2.,2.8,4.)
    h1==.1 && println("growth ",g);@printf("%-8.2f",h1);for w in ways;r=solve(h1,g,w);@printf("%9.2f%s",100dcf(at(r,Y0),Uref),r.res<1e-7 ? " " : "!");end;println()
end
