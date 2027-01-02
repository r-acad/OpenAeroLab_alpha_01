# layer.jl : how far the wall friction is off when the turbulence variable omega is set at the wall in different ways. One-dimensional wall layer under constant shear, SST model near the wall (F1 = 1),
# wall units, cells growing at a fixed rate from a first cell of height h1 to y+ = Y. Same discretisation as the low-speed solver's: cell centres, two-point diffusion, values at the faces averaged, k = 0 at the wall.
# ways: "face" = the solver now: 60/(beta1 d1^2) on the wall face, d1 the first centre; "pinN" = the N cells next to the wall hold the exact 6/(beta1 y^2); "pinY" = all cells below y+ = Y0 do;
#       "sub" = the exact solution's own discretisation error is taken out: with v = 6/(beta1 y^2), which solves (v)'' = beta1 v^2, the source -(discrete diffusion of v - beta1 v^2 h) is added in
#               every cell (the wall face as in "face"), so that v is an exact solution of the discrete equation; the source depends on the mesh alone and dies out as 1/y^4; "subN": in the first N cells only;
#       "exp" = the wall part of omega's diffusion taken from its exact shape: fluxes for w = C/y^2 exact (the difference of 1/y^2 replaced by the exact slope) in all faces below y+ = 5
# The change of friction at a fixed outer speed: dCf/Cf = -2 (dU/U)/(1 + 1/(kappa U)).
using Printf, LinearAlgebra
const B1=.075;const BS=.09;const SK=.85;const SW=.5;const K=.41;const GA=B1/BS-SW*K^2/sqrt(BS);const A1=.31
grid(h1,g,Y)=(y=[0.,h1];while y[end]<Y;push!(y,y[end]+(y[end]-y[end-1])*g);end;y)          # faces
function solve(h1,g,way;Y=1500.,it=60000,tol=1e-11)
    f=grid(h1,g,Y);n=length(f)-1;y=(f[1:n].+f[2:n+1])./2;h=diff(f);yt=f[end];wex(y)=6/(B1*y^2);wlog(y)=1/(sqrt(BS)*K*y)
    k=[min(1/sqrt(BS),.05y^2) for y in y];w=[hypot(wex(y),wlog(y)) for y in y];kt=1/sqrt(BS);wt=wlog(yt);u=zeros(n);nut=zeros(n);S=zeros(n)
    pin=startswith(way,"pinY") ? count(<(parse(Float64,way[5:end])),y) : startswith(way,"pin") ? parse(Int,way[4:end]) : 0
    res=1.
    for q in 1:it
        nf=[(nut[j]+nut[j+1])/2 for j in 1:n-1];dy=diff(y);tau=ones(n+1)
        un=zeros(n);un[1]=y[1];for j in 1:n-1;un[j+1]=un[j]+dy[j]/(1+nf[j]);end                # the shear is 1 in every face: the momentum equation integrated
        uw=vcat(0.,[(h[j+1]*un[j]+h[j]*un[j+1])/(h[j]+h[j+1]) for j in 1:n-1],un[n]+(yt-y[n])/(1+nut[n]));S=abs.(diff(uw)./h)
        S2=S.^2;ntn=[A1*k[j]/max(A1*w[j],S[j]) for j in 1:n];r=.3;nut=(1-r).*nut.+r.*ntn
        function tri(sig,x,src,lin,wallval,topval,slope)                                       # implicit diffusion - lin x + src = 0
            a=zeros(n-1);b=zeros(n);c=zeros(n-1);d=src.*h
            for j in 1:n-1;G=(1+sig*(nut[j]+nut[j+1])/2)/dy[j];b[j]+=G;b[j+1]+=G;c[j]-=G;a[j]-=G;end
            b[1]+=1/y[1];d[1]+=wallval/y[1];G=(1+sig*nut[n])/(yt-y[n]);b[n]+=G;d[n]+=G*topval;b.+=lin.*h
            slope===nothing || (d.+=slope);(a,b,c,d)
        end
        P=min.(nut.*S2,10BS.*k.*w);a,b,c,d=tri(SK,k,P,BS.*w,0.,kt,nothing);kn=Tridiagonal(a,b,c)\d
        Pw=GA.*min.(S2,10BS.*w.*max.(A1.*w,S)./A1)
        sl=nothing
        if way=="exp"                                                                          # exact slope of the viscous shape C/y^2 in the faces near the wall, C from the two cells
            sl=zeros(n);for j in 1:n-1;f[j+1]>5 && break;C=(w[j]*y[j]^2+w[j+1]*y[j+1]^2)/2;ex=-2C/f[j+1]^3;fd=C*(1/y[j+1]^2-1/y[j]^2)/dy[j];e=ex-fd;sl[j]+=e;sl[j+1]-=e;end
        end
        if startswith(way,"sub")
            v=wex.(y);R=zeros(n);for j in 1:n-1;F=(v[j+1]-v[j])/dy[j];R[j]+=F;R[j+1]-=F;end;R[1]+=(60/(B1*y[1]^2)-v[1])/y[1];R[n]+=(wex(yt)-v[n])/(yt-y[n]);R.-=B1.*v.^2 .*h;sl=-R
            length(way)>3 && (sl[parse(Int,way[4:end])+1:end].=0)
        end
        a,b,c,d=tri(SW,w,Pw.+B1.*w.^2,2B1.*w,60/(B1*y[1]^2),wt,sl)
        for j in 1:max(pin,way=="exp" ? 1 : 0);b[j]=1;j<n && (c[j]=0);j>1 && (a[j-1]=0);d[j]=wex(y[j]);end
        wn=Tridiagonal(a,b,c)\d;res=maximum(abs,(un.-u)./max.(abs.(un),1e-9));u=un;k=max.(kn,1e-12);w=max.(wn,1e-12);res<tol && q>50 && break
    end
    ut=u[n]+(yt-y[n])/(1+nut[n]);(y=y,u=u,k=k,w=w,nut=nut,U=ut,Y=yt,n=n,res=res)
end
at(r,Y)=(x=log(Y);j=searchsortedlast(r.y,Y);f=(x-log(r.y[j]))/log(r.y[j+1]/r.y[j]);(1-f)*r.u[j]+f*r.u[j+1])
dcf(U,Uref)=-2*(U-Uref)/Uref/(1+1/(K*Uref))
if abspath(PROGRAM_FILE)==@__FILE__
    REF=solve(.02,1.02,"pin3");Y0=1000.;Uref=at(REF,Y0);REF2=solve(.01,1.02,"face");REF3=solve(.04,1.04,"pin3")
    @printf("reference U+(1000) %.5f (%d cells, change %.0e); first cell halved and the solver's way %.5f; twice as coarse %.5f\n",Uref,REF.n,REF.res,at(REF2,Y0),at(REF3,Y0))
    println("change of friction in per cent; first cell's height in wall units; (Fine: about 0.4; Standard: about 2.8)")
    ways=["face","pin3","pinY2.5","exp","sub","sub5","sub10"];@printf("%-8s",  "h1+");foreach(w->@printf("%9s",w),ways);println("   cells")
    for g in (1.12,1.06,1.18), h1 in (.1,.2,.4,.8,1.4,2.,2.8,4.);h1==.1 && println("growth ",g);@printf("%-8.2f",h1);r=nothing;for w in ways;r=solve(h1,g,w);@printf("%9.2f%s",100dcf(at(r,Y0),Uref),r.res<1e-7 ? " " : "!");end;println("  ",r.n);end
end
