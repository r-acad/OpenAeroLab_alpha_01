# wall_cp.jl <mesh .jls> <flow> <out.csv> : pressure coefficient in the first cells along each element (flows of run_me.jl), and the normal force of each element (main: normal to the chord; flap: normal to its own chord)
using Serialization,Printf
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
m=deserialize(ARGS[1]);f=deserialize(ARGS[2]);D=Dict{NTuple{4,Float64},Int}();for q in axes(f.cnode,2);for i in 1:4;a,b=f.cnode[i,q],f.cnode[mod1(i+1,4),q];D[(f.xn[a],f.yn[a],f.xn[b],f.yn[b])]=q;D[(f.xn[b],f.yn[b],f.xn[a],f.yn[a])]=q;end;end
key(X,Y,i)=(X[i,1],Y[i,1],X[i+1,1],Y[i+1,1]);n=length(f.p);far=argmax((f.xn[f.cnode[1,q]]-0.5)^2+f.yn[f.cnode[1,q]]^2 for q in 1:n)
@printf("largest p %.4f smallest %.4f, speeds up to %.3f\n",maximum(f.p),minimum(f.p),maximum(hypot.(f.u,f.v)));miss=0
open(ARGS[3],"w") do io;println(io,"element,face,x,y,cp,u_t")
for (e,b) in enumerate(m.blocks)
    NI=size(b.X,1)-1;fx=0.;fy=0.
    for i in b.nw+1:NI-b.nw
        q=get(D,key(b.X,b.Y,i),0);q==0 && (global miss+=1;continue);cp=2f.p[q];dx=b.X[i+1,1]-b.X[i,1];dy=b.Y[i+1,1]-b.Y[i,1];l=hypot(dx,dy);nx,ny=-dy/l,dx/l;fx-=cp*nx*l;fy-=cp*ny*l
        @printf(io,"%d,%d,%.6f,%.6f,%.5f,%.5f\n",e,i-b.nw,(b.X[i,1]+b.X[i+1,1])/2,(b.Y[i,1]+b.Y[i+1,1])/2,cp,(f.u[q]*dx+f.v[q]*dy)/l)
    end
    d=e==1 ? 0. : 40.;@printf("element %d: %d faces, x-force %.4f, y-force %.4f, normal to its own chord %.4f\n",e,NI-2b.nw,fx,fy,fy*cosd(d)+fx*sind(d))
end;end;println("faces not found ",miss)
