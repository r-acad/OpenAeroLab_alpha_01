# case_gaw30.jl <deflection> <gap> <overlap> <out.jls>: GA(W)-1 with the 30 % Fowler flap and the standard hollow (cases/gaw1_flap30/SOURCE.md), lengths in chords of the nested section; spacings and builder of case_gaw1.jl
include("case_gaw1.jl");const G30=joinpath(@__DIR__,"..","cases","gaw1_flap30")
side30(f,s)=(a=readdlm(joinpath(G30,f),',';header=true)[1];r=a[a[:,1].==s,:];(Float64.(r[:,2]),Float64.(r[:,3])))
function geometry()                                                       # flap nose: the circle of the table's radius (0.0122) from 80 degrees below its foremost point to 58 above
    xu,zu=side30("main_airfoil.csv","upper");xl,zl=side30("main_airfoil.csv","lower");fu,gu=side30("flap.csv","upper");fl,gl=side30("flap.csv","lower");th=-80:11.5:58;r=0.0122
    x=[reverse(xl);xu];X=[reverse(fl);r.*(1 .-cosd.(th));fu[2:end]];outline(x,[reverse(zl);zu];tol=1e-4,slack=fair.(x,0.05)),outline(X,[reverse(gl);-0.0192.+r.*sind.(th);gu[2:end]];tol=1e-4,slack=fair.(X,0.045))
end
if abspath(PROGRAM_FILE)==@__FILE__
    if length(ARGS)<4       # the pivot of Figure 42 (0.775, 0), moved by (0.2844, -0.0646) and turned by 35 degrees, must give the slot of the table: gap 0.030, overlap 0.012
        m,f=geometry();te=at(m,0.);r=placed(f,35.,0.,0.);p=poly(r);o=(.775+.2844-.075cosd(35),-.0646+.075sind(35));@printf("slot from the pivot's table: gap %.4f (0.030), overlap %.4f (0.012); trailing edge %.4f %.4f\n",minimum(hypot(q[1]+o[1]-te[1],q[2]+o[2]-te[2]) for q in p),te[1]-minimum(first,p)-o[1],te...)
        for (n,o) in (("main",m),("flap",f));q=poly(o;n=400);open(joinpath(G30,"check_$n.csv"),"w") do io;for a in q;println(io,a[1],",",a[2]);end;end;end;exit()
    end
    t0=time();m,f,bm,bf=build(parse.(Float64,ARGS[1:3])...);for (n,b) in (("main",bm),("flap",bf));@printf("%s block %d x %d, wake %d x %d\n",n,size(b.X,1)-1,size(b.X,2)-1,b.nw,size(b.Xs,2)-1);end
    let k=FI==1 ? 15 : size(bf.Xs,2)÷2+1
        q=(bf.Xs[end,k],bf.Ys[end,k]);e=(bf.Xs[end,k]-bf.Xs[end-1,k],bf.Ys[end,k]-bf.Ys[end-1,k]);l=hypot(e...);src=wake_sources(q...;h0=0.008/FI,slope=0.06/FI,L=20.,w0=0.03,spread=0.02,e=(cosd(15),-sind(15)))
        serialize(ARGS[4],(;blocks=[bm,bf],xn=Float64[],yn=Float64[],c=NTuple{4,Int}[],far=NTuple{2,Int}[]));xn,yn,c,far=fill_quads([bm,bf];sources=src,smooth=30,g=0.2/FI,nfar=fi(48))
        nw=sum((size(b.X,1)-1)*(size(b.X,2)-1)+b.nw*(size(b.Xs,2)-1) for b in (bm,bf));@printf("%.1f s: %d wall and strip cells, %d cells outside, %d far edges\n",time()-t0,nw,length(c),length(far));serialize(ARGS[4],(;blocks=[bm,bf],xn,yn,c,far))
    end
end
