# law2.jl: law.jl's question again with the runs of c50, c25 and l50 (26 December, afternoon): which law in the tail's shape gives the lost lift, and how well is each shape predicted without itself?
# Every shape and point with three runs, each at its own required lift (l50 at 0.90 of the lifts). Point 1 is listed apart: it decides.
include("renew.jl")
const ALL=vcat([(s,z,1.) for (s,z) in SETS],[("l50",vec(readdlm("results/s3_a50t_d_050_lifts_x_090.z")),.9)])
ang(S,a,c)=rad2deg(atan(lin(S...,a)-lin(S...,c),c-a))
th(u,l,x)=100(lin(u...,x)-lin(l...,x)); cam(u,l,x)=50(lin(u...,x)+lin(l...,x))
D=NamedTuple[]
for (s,z,f) in ALL,k in 1:6;S=runs(s,k);(length(S)==3 || s=="g62") || continue;x,y=section(z,k);b=basis(x,y);u,l=sides(x,y);cl=f*CL0[k]
    a=[q[1] for q in S];c=[q[2] for q in S];lam,loss=hcat([cli(b,v) for v in a],-ones(length(a)))\c;lost=cl*(1/lam-1)+loss/lam
    G=2hypot(b.g0,b.g9);push!(D,(s=s,k=k,cl=cl,lost=lost,G=G,t1=ang(u,.97,.995),t2=ang(u,.9,.97),t3=ang(u,.8,.9),b1=-ang(l,.97,.995),b=-ang(l,.9,.97),b3=-ang(l,.8,.9),t9=th(u,l,.9),t8=th(u,l,.8),t7=th(u,l,.7),tm=maximum(th(u,l,q) for q in .2:.02:.6),c9=cam(u,l,.9),c7=cam(u,l,.7)));end
println(length(D)," cases: ",join(["$(d.s)$(d.k)" for d in D]," "))
F=[("old: t1 t2 t9 cl",d->[1,d.t1,d.t2,d.t9,d.cl]),("t1 t2 t3 t9 cl",d->[1,d.t1,d.t2,d.t3,d.t9,d.cl]),("t1 t2 t9 t7 cl",d->[1,d.t1,d.t2,d.t9,d.t7,d.cl]),("t1 t2 t9 tm cl",d->[1,d.t1,d.t2,d.t9,d.tm,d.cl]),
   ("t1 t2 b cl",d->[1,d.t1,d.t2,d.b,d.cl]),("t1 t2 t3 b cl",d->[1,d.t1,d.t2,d.t3,d.b,d.cl]),("t1 t2 t3 cl",d->[1,d.t1,d.t2,d.t3,d.cl]),("t1 t2 t3 tm cl",d->[1,d.t1,d.t2,d.t3,d.tm,d.cl]),
   ("t1 t2 t9 c9 cl",d->[1,d.t1,d.t2,d.t9,d.c9,d.cl]),("t1 t2 t9 cl t2*cl",d->[1,d.t1,d.t2,d.t9,d.cl,d.t2*d.cl]),("t1 t2 t9 cl t1*cl",d->[1,d.t1,d.t2,d.t9,d.cl,d.t1*d.cl]),("t1 t2 t3 t8 cl",d->[1,d.t1,d.t2,d.t3,d.t8,d.cl]),("t2 t3 t9 cl",d->[1,d.t2,d.t3,d.t9,d.cl])]
fit(E,g)=reduce(vcat,[permutedims(g(d)) for d in E])\[d.lost for d in E]
for (n,g) in F
    c=fit(D,g);r=[dot(g(d),c)-d.lost for d in D];o=[(e=[q for q in D if q.s!=d.s];dot(g(d),fit(e,g))-d.lost) for d in D]
    @printf("%-20s fit worst %.4f rms %.4f | without the shape worst %.4f rms %.4f | point 1 without the shape: %s\n",n,maximum(abs.(r)),norm(r)/sqrt(length(r)),maximum(abs.(o)),norm(o)/sqrt(length(o)),join([@sprintf("%s %+.4f",D[i].s,o[i]) for i in eachindex(D) if D[i].k==1]," "));end
println("\nshape point  lift  lost   lift per degree   t1    t2    t3    b     t9   t7   tm")
for d in D;@printf("%-5s p%d %.3f %.4f %.4f  %5.1f %5.1f %5.1f %5.1f %.2f %.2f %.2f\n",d.s,d.k,d.cl,d.lost,d.G*pi/180,d.t1,d.t2,d.t3,d.b,d.t9,d.t7,d.tm);end
