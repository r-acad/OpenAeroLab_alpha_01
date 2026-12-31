# panels.jl: JXfoil's lift and lowest pressure at a fixed angle against the number of panels and their share at the trailing edge (cterat, XFOIL's TE/LE density ratio); point 1 and point 3 of ac75g, and NACA 2412
push!(empty!(ARGS),"check","d=0.25");s=read(joinpath(@__DIR__,"scan.jl"),String);include_string(Main,replace(s,"\nmain()\n"=>"\n"),joinpath(@__DIR__,"scan.jl"))
let z=vcat(zeros(NM),FLAP0),o=outline(z),f(k)=(t=turn(o...,FLAP0[k],mid(o...));Airfoil("p$k",t[1],t[2]))
    S=[("p1",f(1),1.7,RE[1]),("p3",f(3),1.1,RE[3]),("2412",naca4_airfoil(2412;n=401),1.7,3.5e6)]
    J=[(q,n,c) for q in 1:3 for (n,c) in ((160,.15),(240,.15),(320,.15),(160,.6),(240,.6),(320,.6),(240,1.2),(320,1.2))];R=Vector{String}(undef,length(J))
    Threads.@threads :dynamic for i in eachindex(J);q,n,c=J[i];m,af,a,re=S[q];g=repanel_airfoil(af;npan=n,cterat=c)
        te=hypot(g.x[1]-g.x[2],g.y[1]-g.y[2]);v=solve_inviscid_case(g,a;repanel=false)
        R[i]=try r=solve(g,a,re);l=lows(r);@sprintf("%-4s %d panels cterat %.2f last panel %.4f: CL %.4f (inviscid %.4f) CD %.5f lowest %.4f conv %s H at the end %.2f/%.2f",m,n,c,te,r.cl,v.cl,r.cd,minimum(l),r.provenance.converged,NaN,NaN) catch e;"$m $n $c failed: "*first(sprint(showerror,e),90) end;end
    foreach(println,R)
end
