# tunnel_walls.jl <mesh .jls> <tunnel height in chords> <angles a,b,..> : friction-free lift of the section with its flap in free air and between two flat walls (vortex panels of linear strength on every element, walls by the closed sum of images),
# and what the usual linear wall correction (Pope: streamline curvature, solid and wake blockage) leaves of the walls' effect. ONLY the walls' effect on a flow without friction. Test: a cylinder and a flat-plate limit in `test()`
using LinearAlgebra,Serialization,Printf
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
const Q=((-0.9061798459386640,0.2369268850561891),(-0.5384693101056831,0.4786286704993665),(0.,0.5688888888888889),(0.5384693101056831,0.4786286704993665),(0.9061798459386640,0.2369268850561891))
# velocity (u-iv) at z of a unit vortex at z0: free part 1/(2 pi i (z-z0)) (lift positive for clockwise is set by the sign of the solution); rest = the walls' images
images(z,z0,H)=(a=pi*(z-z0)/2H;s=abs(a)<1e-3 ? a/3 : coth(a)-1/a;(pi/2H)*s-(pi/2H)*coth(pi*(z-conj(z0)-im*H)/2H))/(2pi*im)
function influence(z,z1,z2,H)      # linear vortex panel z1->z2, strengths g1 at z1, g2 at z2: complex velocities per unit of each
    L=abs(z2-z1);t=(z2-z1)/L;w=(z-z1)/t;lg=log(w/(w-L));I0=lg;I1=w*lg-L          # integrals of 1/(w-s) and s/(w-s)
    a=(I0-I1/L)/(2pi*im)/t;b=(I1/L)/(2pi*im)/t
    H>0 && for (x,q) in Q;s=(1+x)/2;k=images(z,z1+s*(z2-z1),H)*q*L/2;a+=(1-s)*k;b+=s*k;end;a,b
end
function solve(E,al,H)
    off=cumsum([0;length.(E)]);N=off[end];ne=length(E);A=zeros(N,N);r=zeros(N);V=ComplexF64[];mid=ComplexF64[];nr=ComplexF64[];B=zeros(ComplexF64,N-ne,N);row=0;U=H>0 ? 1.0+0im : cis(-deg2rad(al))
    for e in 1:ne,i in 1:length(E[e])-1;z1,z2=E[e][i],E[e][i+1];t=(z2-z1)/abs(z2-z1);n=im*t;row+=1;m=(z1+z2)/2-1e-9n*0;push!(mid,m);push!(nr,n)
        for f in 1:ne,j in 1:length(E[f])-1;a,b= (f==e && i==j) ? self(E[f][j],E[f][j+1],H) : influence(m,E[f][j],E[f][j+1],H);B[row,off[f]+j]+=a;B[row,off[f]+j+1]+=b;end
        A[row,:].=real.(B[row,:].*n);r[row]=-real(U*n)
    end
    for e in 1:ne;row+=1;A[row,off[e]+1]=1;A[row,off[e+1]]=1;end;g=A\r;W=B*g.+U;F=zeros(ComplexF64,ne);G=zeros(ne);M=0.;k=0
    for e in 1:ne,i in 1:length(E[e])-1;k+=1;z1,z2=E[e][i],E[e][i+1];L=abs(z2-z1);t=(z2-z1)/L;gm=(g[off[e]+i]+g[off[e]+i+1])/2;q=real(W[k]*t);v=max(abs(q+gm/2),abs(q-gm/2));cp=1-v^2;f=-cp*nr[k]*L*SGN[];F[e]+=f;G[e]+=gm*L;M-=real(mid[k]-.25)*imag(f)-imag(mid[k])*real(f);end
    F,G,M,U
end
const SGN=Ref(1.0)
function self(z1,z2,H);L=abs(z2-z1);t=(z2-z1)/L;a=(0-(0-1.0))/(2pi*im)/t;b=(0-1.0)/(2pi*im)/t       # on the panel's middle: log part has no normal velocity (mean of both sides)
    H>0 && for (x,q) in Q;s=(1+x)/2;k=images((z1+z2)/2,z1+s*(z2-z1),H)*q*L/2;a+=(1-s)*k;b+=s*k;end;a,b;end
rot(z,al)=z*cis(-deg2rad(al))
function lift(E0,al,H)
    E=H>0 ? [rot.(e.-.25,al).+0im for e in E0] : E0;F,G,M,U=solve(E,al,H);f=sum(F);d=H>0 ? 1.0+0im : cis(deg2rad(al));l=imag(f*conj(d));dr=real(f*conj(d));l,dr,M,sum(G)
end
function ccw(z);A=sum(imag(conj(z[i])*z[mod1(i+1,end)]) for i in eachindex(z));A>0 ? z : reverse(z);end
function naca(n,t);x=(1 .-cos.(range(0,pi,n)))/2;y=@. 5t*(.2969sqrt(x)-.1260x-.3516x^2+.2843x^3-.1036x^4);[complex.(reverse(x),reverse(y));complex.(x[2:end],-y[2:end])];end
if abspath(PROGRAM_FILE)==@__FILE__
    # orientation: outward normal for a counter-clockwise outline is -im*t; forces use it through SGN
    SGN[]=-1.0;e=[naca(120,.12)];l,d,m,g=lift(e,4.,0.);@printf("test, NACA 0012 at 4 degrees, free air: lift %.4f (panel codes 0.483), drag %.5f (0), lift from circulation %.4f\n",l,d,2abs(g))
    l2,d2,m2,_=lift(e,4.,100.);@printf("  walls 100 chords apart: %.4f, drag %.5f\n",l2,d2);s=pi^2/48*.25^2
    l3,d3,m3,_=lift(e,4.,4.);@printf("  walls 4 chords apart: %.4f = %+.2f %%, drag %.5f; linear theory %+.2f %% at the same angle (curvature: lift(1+s) at an angle %.3f larger, solid blockage)\n",l3,100(l3/l-1),d3,100*((1+s+2*.0257*0+2*s*.30)*(1+rad2deg(s/2pi*(l3))/4)-1),rad2deg(s/2pi*l3))
    if length(ARGS)>=3
        q=deserialize(ARGS[1]);H=parse(Float64,ARGS[2]);E=[(f=b.nw+1:size(b.X,1)-b.nw;ccw(complex.(b.X[f,1],b.Y[f,1]))) for b in q.blocks]
        for (k,z) in enumerate(E);z[1]!=z[end] && abs(z[1]-z[end])<1e-9 && (E[k][end]=z[1]);@printf("element %d: %d points, x %.4f to %.4f, gap at the edge %.5f\n",k,length(z),minimum(real,z),maximum(real,z),abs(z[1]-z[end]));end
        for al in parse.(Float64,split(ARGS[3],','));l,d,m,_=lift(E,al,0.);lt,dt,mt,_=lift(E,al,H);s=pi^2/48/H^2;da=rad2deg(s/2pi*(lt+4*(mt)));eb=s*.30;lc=lt*(1-s-2eb);sl=(lift(E,al+1,0.)[1]-l)
            @printf("%5.1f deg: free air %.3f (drag %.4f), between the walls %.3f (drag %.4f, %+.1f %%); corrected linearly %.3f at %.2f deg, free air there %.3f: left over %+.1f %%\n",al,l,d,lt,dt,100(lt/l-1),lc,al+da,l+sl*da,100(lc/(l+sl*da)-1));end
    end
end
