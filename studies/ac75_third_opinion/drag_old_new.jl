# drag_old_new.jl: step 4 of ../cav_newton_20261122/ac75g/PLAN.md: drag at the required lift, low-speed solver, Fine mesh, old section (ac75f, iteration 42) against new (ac75g, iteration 62)
# The run nearest the lift is carried to it with the Standard mesh's slope of drag against lift (old section, runs a and b).
using Printf
case(f)=(m=match(r"CL (\S+) CD (\S+)",last(filter(l->startswith(l,"CASE"),readlines(joinpath(@__DIR__,"results",f)))));(parse(Float64,m[1]),parse(Float64,m[2])))
let L=(0.50,0.26,0.19,0.37,0.18,0.13),T=[split(l) for l in eachline(joinpath(@__DIR__,"results","g62_table.txt")) if occursin(r"^p\d ",l)]
    println("point  lift    old drag (run at lift, carried by)     new drag (run at lift, carried by)     change")
    for k in 1:6
        a,b=case("p$(k)_a.txt"),case("p$(k)_b.txt");s=(a[2]-b[2])/(a[1]-b[1]);o=case(k==1 ? "p1_fine_b.txt" : "p$(k)_fine_a.txt");n=(parse(Float64,T[k][4]),parse(Float64,T[k][6]))
        co,cn=s*(L[k]-o[1]),s*(L[k]-n[1]);@printf("p%d     %.2f    %.6f (%.4f, %+.6f)            %.6f (%.4f, %+.6f)            %+.2f %%\n",k,L[k],o[2]+co,o[1],co,n[2]+cn,n[1],cn,100((n[2]+cn)/(o[2]+co)-1))
    end
end
