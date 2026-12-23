# julia --startup-file=no --project=src tools/tests/airfoil_bspline.jl
# The section curve (src/cmesh/airfoil_bspline.jl) and the marched mesh built on it (marched_airfoil_mesh(::AirfoilBSpline)): evaluation,
# arc length, records, refusals, and the wall nodes ON the curve at their arc-length stations, checked independently of the module (an own
# de Boor evaluation, own foot points, an own Gauss-Legendre arc length). The curve is a closed NACA 0012 fitted by Airfoil Lab
# (apps/airfoil_web/src/geometry/nurbs_airfoil.jl), and the same curve opened to a 0.006-chord base by Airfoil Lab's set_trailing_edge.
using Test, Random, Serialization
const REPOSITORY=normpath(joinpath(@__DIR__,"..",".."))
# Scratch: the private development tree's TEMP_DELETEABLE when that tree exists (LUDWIG_PRIVATE_ROOT, or the folder beside the
# repository), otherwise the system's temporary directory, so that a plain clone never gains a folder beside itself.
const PRIVATE_TEMP=normpath(joinpath(get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(REPOSITORY,"..","02_PRIVATE_PROJECT_DEVELOPMENT")),"TEMP_DELETEABLE"))
const SCRATCH=isdir(PRIVATE_TEMP) ? joinpath(PRIVATE_TEMP,"airfoil_bspline_tests") : tempdir()
mkpath(SCRATCH); const TMP=mktempdir(SCRATCH)
include(joinpath(REPOSITORY,"src","cmesh","cmesh_gen.jl")); const C=CMeshGen
include(joinpath(REPOSITORY,"apps","airfoil_web","src","geometry","nurbs_airfoil.jl")); const A=AirfoilNurbs

yt(x)=5*.12*(.2969*sqrt(x)-.126x-.3516x^2+.2843x^3-.1036x^4)          # the closed-edge NACA 0012 thickness
xs=[.5*(1-cospi(k/200)) for k in 0:200]; ys=[x==1.0 ? 0.0 : yt(x) for x in xs]
S0,dfit=A.fit_outline(vcat(reverse(xs),xs[2:end]),vcat(-reverse(ys),ys[2:end]);degree=4,ncp=40,name="naca0012_closed")
const B=C.AirfoilBSpline(S0.p,S0.U,S0.P;name="naca0012_closed")
const Sb=A.set_trailing_edge(S0,0.006); const Bb=C.AirfoilBSpline(Sb.p,Sb.U,Sb.P;name="naca0012_te006")
kw=(;n_foil=128,n_wake=32,n_normal=48,dn1=1e-4,far=20.0,te_ds=2e-3,wake_aspect=100.0)

# the test's own curve mathematics: de Boor (Piegl and Tiller A3.1), the derivative curve (eq. 3.8), Gauss-Legendre nodes by Newton
function deboor(U,P,p,u)
    n=size(P,1);k=u>=U[n+1] ? n : searchsortedlast(U,u);k=clamp(k,p+1,n)
    d=[P[j,:] for j in k-p:k]
    for r in 1:p,j in p:-1:r
        i=j+k-p;a=(u-U[i])/(U[i+p-r+1]-U[i]);d[j+1]=(1-a).*d[j].+a.*d[j+1]
    end
    d[p+1]
end
dcurve(U,P,p)=(Q=zeros(size(P,1)-1,2);for i in 1:size(P,1)-1;Q[i,:]=p.*(P[i+1,:].-P[i,:])./(U[i+p+1]-U[i+1]);end;(U[2:end-1],Q,p-1))
function gl(n)
    x=zeros(n);w=zeros(n)
    for i in 1:n
        z=cos(pi*(i-.25)/(n+.5));dp=0.0
        for _ in 1:100
            p0,p1=1.0,z;for k in 2:n;p0,p1=p1,((2k-1)*z*p1-(k-1)*p0)/k;end
            dp=n*(z*p1-p0)/(z^2-1);dz=p1/dp;z-=dz;abs(dz)<1e-16&&break
        end
        p0,p1=1.0,z;for k in 2:n;p0,p1=p1,((2k-1)*z*p1-(k-1)*p0)/k;end
        dp=n*(z*p1-p0)/(z^2-1);x[i]=z;w[i]=2/((1-z^2)*dp^2)
    end
    x,w
end
const GX,GW=gl(12)
"The arc length from u = a to u = b (one knot span) by m Gauss-Legendre pieces of the speed of the derivative curve D."
arcseg(D,a,b,m)=(h=(b-a)/m;sum(GW[q]*h/2*hypot(deboor(D...,a+h*(j+(GX[q]+1)/2))...) for j in 0:m-1,q in eachindex(GX)))
"The arc length from 0 to u, each span split into m pieces."
function arc(S,u;m=64)
    D=dcurve(S.U,S.P,S.p);brk=unique(S.U);s=0.0
    for i in 1:length(brk)-1
        brk[i]>=u&&break;s+=arcseg(D,brk[i],min(u,brk[i+1]),m)
    end
    s
end
"The foot point of (x, y) on the curve: a global search over samples on the given side of the leading edge, then Newton on the distance."
function foot(S,x,y,lower)
    D1=dcurve(S.U,S.P,S.p);D2=dcurve(D1...)
    ug=range(0.0,1.0;length=20001);ule=ug[argmin([deboor(S.U,S.P,S.p,u)[1] for u in ug])]
    cand=[u for u in ug if (lower ? u<=ule+.02 : u>=ule-.02)]
    u=cand[argmin([hypot((deboor(S.U,S.P,S.p,v).-(x,y))...) for v in cand])]
    for _ in 1:60
        c=deboor(S.U,S.P,S.p,u);d1=deboor(D1...,u);d2=deboor(D2...,u)
        f=(c[1]-x)*d1[1]+(c[2]-y)*d1[2];fp=d1[1]^2+d1[2]^2+(c[1]-x)*d2[1]+(c[2]-y)*d2[2]
        un=clamp(u-f/fp,0.0,1.0);done=abs(un-u)<=4eps();u=un;done&&break
    end
    u,hypot((deboor(S.U,S.P,S.p,u).-(x,y))...)
end
area(X,Y,i,j)=0.5*((X[i+1,j+1]-X[i,j])*(Y[i,j+1]-Y[i+1,j])-(X[i,j+1]-X[i+1,j])*(Y[i+1,j+1]-Y[i,j]))
positive(X,Y)=all(area(X,Y,i,j)>0 for i in 1:size(X,1)-1,j in 1:size(X,2)-1)
errmsg(f)=try;f();"no error";catch e;sprint(showerror,e);end

@testset "the curve: points, derivatives, ends" begin
    @test dfit<1e-4                                                        # the fit itself (Airfoil Lab's), not under test
    us=vcat(0.0,1.0,unique(B.U),rand(MersenneTwister(11),500))
    @test maximum(maximum(abs.(collect(C.bspline_point(B,u)).-deboor(B.U,B.P,B.p,u))) for u in us)<1e-14
    D1=dcurve(B.U,B.P,B.p)
    @test maximum(maximum(abs.(C.bspline_ders(B,u,1)[2,:].-deboor(D1...,u)))/maximum(abs,deboor(D1...,u)) for u in us)<1e-12
    @test C.bspline_point(B,0.0)==(B.P[1,1],B.P[1,2])&&C.bspline_point(B,1.0)==(B.P[end,1],B.P[end,2])
end

@testset "arc length: the table against an own quadrature; s(u(s)) = s" begin
    T=C.bspline_arc_table(B)
    @test abs(arc(B,1.0;m=64)-arc(B,1.0;m=128))<1e-14                       # the reference converged
    @test abs(T.S-arc(B,1.0))<1e-13
    @test maximum(abs(C.bspline_arc(B,T,u)-arc(B,u)) for u in unique(B.U))<1e-13
    @test maximum(abs(C.bspline_arc(B,T,C.bspline_u_at(B,T,s))-s) for s in range(0,T.S;length=301))<1e-13
end

@testset "sharp mesh: the wall IS the curve" begin
    r=C.marched_airfoil_mesh(B;kw...,alpha_deg=2.0);m=r.mesh;iw=m.NIW+1:m.NIW+m.NIF+1;wu=r.info.wall_u
    @test m.strip===nothing&&positive(m.X,m.Y)&&r.info.area_min>0
    @test length(wu)==length(iw)&&wu[1]==0.0&&wu[end]==1.0&&all(diff(wu).>0)
    @test all(C.bspline_point(B,wu[k])==(m.X[iw[k],1],m.Y[iw[k],1]) for k in eachindex(iw))      # bitwise
    # independent: foot points and arc-length stations found by the test's own mathematics
    nw=length(iw);fp=[foot(B,m.X[iw[k],1],m.Y[iw[k],1],k<=nw÷2+1) for k in 2:nw-1]
    @test maximum(last.(fp))<1e-14
    @test maximum(abs(arc(B,first(fp[k-1]))-r.info.wall_s[k]) for k in 2:nw-1)<1e-12
    @test abs(r.info.curve_length-arc(B,1.0))<1e-13
end

@testset "blunt mesh: base corners exact, strip conforming" begin
    rb=C.marched_airfoil_mesh(Bb;kw...,alpha_deg=4.0,farfield_angle_deg=0.0);m=rb.mesh;s=m.strip;iw=m.NIW+1:m.NIW+m.NIF+1
    @test s!==nothing&&positive(m.X,m.Y)&&positive(s.X,s.Y)
    @test (m.X[iw[1],1],m.Y[iw[1],1])==(Bb.P[1,1],Bb.P[1,2])&&(m.X[iw[end],1],m.Y[iw[end],1])==(Bb.P[end,1],Bb.P[end,2])
    @test (s.X[1,1],s.Y[1,1])==(Bb.P[1,1],Bb.P[1,2])&&(s.X[1,end],s.Y[1,end])==(Bb.P[end,1],Bb.P[end,2])
    @test all(s.X[m.NIW+2-i,1]==m.X[i,1]&&s.Y[m.NIW+2-i,1]==m.Y[i,1] for i in 1:m.NIW+1)
    @test all(C.bspline_point(Bb,rb.info.wall_u[k])==(m.X[iw[k],1],m.Y[iw[k],1]) for k in eachindex(iw))
end

@testset "records: JSON exact both ways with Airfoil Lab, .jls, strictness" begin
    f=joinpath(TMP,"b.json");C.write_airfoil_spline_json(f,B);Bj=C.read_airfoil_spline(f)
    @test Bj.p==B.p&&Bj.U==B.U&&Bj.P==B.P&&Bj.name==B.name&&Bj.design===nothing
    Sa=A.definition(C._json_parse(read(f,String)));@test Sa.U==B.U&&Sa.P==B.P
    # a two-level record: the design knots a sub-multiset of the curve's
    Uc=vcat(zeros(5),ones(5));Bd=C.AirfoilBSpline(B.p,B.U,B.P;design=(;Uc,free=[2,3]))
    fd=joinpath(TMP,"d.json");C.write_airfoil_spline_json(fd,Bd);Bd2=C.read_airfoil_spline(fd)
    @test Bd2.design.Uc==Uc&&Bd2.design.free==[2,3]
    fj=joinpath(TMP,"d.jls");serialize(fj,(;spline=(p=B.p,U=B.U,P=B.P),design=(;Uc,free=[2,3])));Bs=C.read_airfoil_spline(fj)
    @test Bs.U==B.U&&Bs.P==B.P&&Bs.design.free==[2,3]
    bad(t)=(g=joinpath(TMP,"bad.json");write(g,t);errmsg(()->C.read_airfoil_spline(g)))
    txt=read(f,String)
    @test occursin("duplicate key",bad(replace(txt,"\"degree\": 4"=>"\"degree\": 4, \"degree\": 4";count=1)))
    @test occursin("units must be chord",bad(replace(txt,"\"units\": \"chord\""=>"\"units\": \"mm\"")))
    @test occursin("order must be degree + 1",bad(replace(txt,"\"order\": 5"=>"\"order\": 4")))
end

@testset "refusals" begin
    @test occursin("other way",errmsg(()->C.AirfoilBSpline(B.p,1 .-reverse(B.U),reverse(B.P;dims=1))))
    U2=copy(B.U);U2[B.p+2]=0.0;@test occursin("end of the knot range",errmsg(()->C.AirfoilBSpline(B.p,U2,B.P)))
    @test occursin("degree must be 2 to 9",errmsg(()->C.AirfoilBSpline(1,B.U,B.P)))
    @test occursin("must be clamped",errmsg(()->C.AirfoilBSpline(B.p,collect(range(0.0,1.0;length=length(B.U))),B.P)))
    Pz=copy(B.P);for i in 10:10+B.p-1;Pz[i,:]=B.P[10,:];end              # p coincident control points: the curve stops (a cusp)
    @test occursin("the curve stops",errmsg(()->C.AirfoilBSpline(B.p,B.U,Pz)))
    Pg=copy(B.P);Pg[end,:]=B.P[1,:].+(0.0,5e-9)                             # a trailing-edge gap in (0, 1e-8]: neither sharp nor blunt
    @test occursin("not above 1e-8",errmsg(()->C.marched_airfoil_mesh(C.AirfoilBSpline(B.p,B.U,Pg);kw...,alpha_deg=0.0)))
    @test occursin("n_foil must be even",errmsg(()->C.marched_airfoil_mesh(B;kw...,n_foil=127,alpha_deg=0.0)))
end
