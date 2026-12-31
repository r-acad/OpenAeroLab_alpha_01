# case_gaw1.jl <deflection> <gap> <overlap> <out.jls>: (FINE=1.5 divides every spacing but the first layer's height by it) GA(W)-1 with the 29 % Fowler flap (cases/gaw1_fowler29/SOURCE.md), lengths in chords of the nested section
include("hybrid.jl");using DelimitedFiles,Serialization,Printf;const FI=parse(Float64,get(ENV,"FINE","1"));fi(n)=2round(Int,n*FI/2);const G=joinpath(@__DIR__,"..","cases","gaw1_fowler29")
side(f,s)=(a=readdlm(joinpath(G,f),',';header=true)[1];r=a[a[:,1].==s,:];(Float64.(r[:,2]),Float64.(r[:,3])))
lin(x,X,Y)=(k=clamp(searchsortedlast(X,x),1,length(X)-1);w=(x-X[k])/(X[k+1]-X[k]);(1-w)*Y[k]+w*Y[k+1])
# FAIR=<k>: behind the nose the outline may leave the rounded tables k times as far as at the nose (1e-4 of the chord), so that it is smooth; 1 = as before
const KF=parse(Float64,get(ENV,"FAIR","1"));fair(x,x0)=KF==1 ? 1. : 1+(KF^2-1)*clamp((x-x0)/0.03,0,1)
function geometry()
    xu,zu=side("main_airfoil.csv","upper");xl,zl=side("main_airfoil.csv","lower");fu,gu=side("flap.csv","upper");fl,gl=side("flap.csv","lower");c=Float64.(readdlm(joinpath(G,"cove.csv"),',';header=true)[1]);xt=0.96;e=0.0025
    hx=[.745;.76;.78;.80;.82;.84;.86;.88;.90;.915;.93;.945];hz=[min(lin(x-0.71,fu,gu)+0.0005,lin(x,xu,zu)-e-0.03*(xt-x)) for x in hx];a=xl.<=0.626                              # the hollow behind x/c 0.729: along the nested flap
    x=[xt;reverse(hx);reverse(c[:,1]);reverse(xl[a])];z=[lin(xt,xu,zu)-e;reverse(hz);reverse(c[:,2]);reverse(zl[a])];b=(xu.>0) .& (xu.<0.955);x=[x;xu[b];xt];z=[z;zu[b];lin(xt,xu,zu)]
    X=[reverse(fl);fu[2:end]];Z=[reverse(gl);gu[2:end]];outline(x,z;tol=1e-4,slack=fair.(x,0.05)),outline(X,Z;tol=1e-4,slack=fair.(X,0.045))
end
function build(deg,gap,ov;kw...)
    m,f0=geometry();te=at(m,0.);f=in_slot(f0,te,deg,gap,ov);pm=poly(m);pf=poly(f);Lw=0.12;pa=path_along(m,pf,Lw);wk=[pa(s)[1] for s in range(0,Lw;length=400)];append!(wk,[wk[end].+k*0.001 .*pa(Lw)[2] for k in 1:150])
    bm=element_block(m,[pf];H=0.055,rows=fi(48),dsmax=0.010/FI,dste=2.5e-4/FI,turn=5/FI,ns=fi(24),Lw,path=pa,dsend=0.0012/FI);bf=element_block(f,[pm,wk];H=0.03,rows=fi(48),dsmax=0.005/FI,dste=3e-4/FI,turn=5/FI,Lw=0.2,ns=fi(28),dsend=0.0015/FI);(m,f,bm,bf)
end
if abspath(PROGRAM_FILE)==@__FILE__
    t0=time();m,f,bm,bf=build(parse.(Float64,ARGS[1:3])...);for (n,o) in (("main",m),("flap",f));k=[frame(o,s)[2] for s in range(0,o.s[end];length=4001)];@printf("%s: length %.4f, largest curvature %.0f, hollow %.1f\n",n,o.s[end],maximum(k),minimum(k));end
    for (n,b) in (("main",bm),("flap",bf));@printf("%s block %d x %d, wake %d x %d\n",n,size(b.X,1)-1,size(b.X,2)-1,b.nw,size(b.Xs,2)-1);end
    local k=size(bf.Xs,2)÷2+1;FI==1 && (k=15);q=(bf.Xs[end,k],bf.Ys[end,k]);e=(bf.Xs[end,k]-bf.Xs[end-1,k],bf.Ys[end,k]-bf.Ys[end-1,k]);l=hypot(e...);src=wake_sources(q...;h0=0.008/FI,slope=0.06/FI,L=20.,w0=0.03,spread=0.02,e=(cosd(15),-sind(15)))
    serialize(ARGS[4],(;blocks=[bm,bf],xn=Float64[],yn=Float64[],c=NTuple{4,Int}[],far=NTuple{2,Int}[]));xn,yn,c,far=fill_quads([bm,bf];sources=src,smooth=30,g=0.2/FI,nfar=fi(48));nw=sum((size(b.X,1)-1)*(size(b.X,2)-1)+b.nw*(size(b.Xs,2)-1) for b in (bm,bf))
    @printf("%.1f s: %d wall and strip cells, %d cells outside, %d far edges\n",time()-t0,nw,length(c),length(far));serialize(ARGS[4],(;blocks=[bm,bf],xn,yn,c,far))
end
