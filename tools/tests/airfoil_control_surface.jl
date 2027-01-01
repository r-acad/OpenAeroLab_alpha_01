# The control surface of Airfoil Lab: the turned outline, the request, the mesh settings that follow from it, refusals, a saved study.
#   julia --startup-file=no --project=third_party/JXfoil tools/tests/airfoil_control_surface.jl
using Test
const REPOSITORY=normpath(joinpath(@__DIR__,"..",".."))
const SCRATCH=normpath(joinpath(get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(REPOSITORY,"..","02_PRIVATE_PROJECT_DEVELOPMENT")),"TEMP_DELETEABLE","airfoil_control_tests"))
mkpath(SCRATCH)
ENV["LUDWIG_PRIVATE_ROOT"]=mktempdir(SCRATCH)
include(joinpath(REPOSITORY,"apps","airfoil_web","src","server.jl"))
const A=AirfoilWeb
const C=A.ControlSurface
const NACA=Dict("kind"=>"naca4","id"=>"2412")
case(foil;flow=Dict(),backends=["lowspeed"],k...)=A._validated_case(Dict("airfoil"=>foil,"backends"=>backends,"flow"=>merge(Dict{String,Any}("reynolds"=>3e6,"alpha_deg"=>2.0),flow));k...)
turned(foil,angle;hinge=0.75,more...)=merge(foil,Dict("control"=>merge(Dict{String,Any}("hinge"=>hinge,"angle_deg"=>angle),Dict{String,Any}(String(k)=>v for (k,v) in more))))
points(c)=(c["airfoil"]["coordinates"]["x"],c["airfoil"]["coordinates"]["y"])
message(f)=try;f();"";catch err;err isa ArgumentError ? err.msg : rethrow();end
"The outline's steps on the control's nose: chords of the circle of radius `r` about the hinge H, each over the same share of the angle."
arc(x,y,H,r,angle)=count(k->all(i->abs(hypot(x[i]-H[1],y[i]-H[2])-r)<3e-6,(k,k+1)) && abs(hypot(x[k+1]-x[k],y[k+1]-y[k])-2r*sind(abs(angle)/2C.ARC))<1e-7,1:length(x)-1)
"The section's height on one side at x, from the outline's nodes (upper: from the first node to the nose)."
function height(x,y,at,upper)
    n=argmin(x);r=upper ? (n:-1:1) : (n:length(x));k=findfirst(i->x[r[i]]<=at<=x[r[i+1]],1:length(r)-1);i,j=r[k],r[k+1]
    y[i]+(y[j]-y[i])*(at-x[i])/(x[j]-x[i])
end

@testset "The turned outline" begin
    x0,y0=points(case(turned(NACA,0.0)))
    base=A.AirfoilJXBackend.JXfoil.naca4_airfoil(2412;n=401)
    @test all(abs(height(x0,y0,at,up)-height(base.x,base.y,at,up))<2e-6 for at in (.02,.3,.6,.9) for up in (true,false))   # not turned: the section itself
    hinge=minimum(x0)+.75*(maximum(x0)-minimum(x0))                                                                         # three quarters of the section's own extent
    q=C.nose(case(turned(NACA,20.0))["airfoil"]);middle=q["hinge"][2];@test q["hinge"][1]≈hinge atol=1e-12
    clear(up)=minimum(hypot(x0[i]-hinge,y0[i]-middle) for i in eachindex(x0) if (y0[i]>middle)==up)                          # from the hinge to the nearest node of a side
    @test q["radius_upper"]≈q["radius_lower"] atol=1e-9                                                                      # the hinge midway: one circle
    @test 0<clear(true)-q["radius_upper"]<1e-4 || clear(true)≈q["radius_upper"];@test abs(clear(false)-q["radius_lower"])<1e-4  # its radius is the distance to the surface
    for angle in (10.0,20.0,-15.0,40.0)
        x,y=points(case(turned(NACA,angle)));c,s=cosd(angle),sind(angle)
        back(px,py)=(hinge+(px-hinge)*c-(py-middle)*s,middle+(px-hinge)*s+(py-middle)*c)                                        # a node of the control turned back
        for i in (1,length(x)); bx,by=back(x[i],y[i]);j=i==1 ? 1 : length(x0);@test hypot(bx-x0[j],by-y0[j])<1e-6;end     # both corners of the trailing edge turn as one
        @test hypot(x[1]-x[end],y[1]-y[end])≈hypot(x0[1]-x0[end],y0[1]-y0[end]) atol=1e-12                               # its thickness is kept
        @test all(abs(height(x,y,at,up)-height(x0,y0,at,up))<1e-5 for at in (.02,.3,.6) for up in (true,false))           # and the section ahead of the hinge
        radius=[hypot(x[i]-hinge,y[i]-middle) for i in eachindex(x) if (y[i]>middle)==(angle>0)]
        @test arc(x,y,(hinge,middle),q["radius_upper"],angle)==C.ARC && count(r->abs(r-q["radius_upper"])<1e-6,radius)>C.ARC # the side that opens follows the control's nose
        bend=[atand((x[i]-x[i-1])*(y[i+1]-y[i])-(y[i]-y[i-1])*(x[i+1]-x[i]),(x[i]-x[i-1])*(x[i+1]-x[i])+(y[i]-y[i-1])*(y[i+1]-y[i])) for i in 2:length(x)-1]
        near=[bend[i-1] for i in 2:length(x)-1 if abs(x[i]-hinge)<.12]
        @test maximum(near)<abs(angle)/C.ARC+.3 && count(<(-1.5),near)==1 && abs(minimum(near)+abs(angle))<1.5                # without a corner; the one corner is where the control enters the fixed part
        @test y[1]-y0[1]≈(-(x0[1]-hinge)*s+(y0[1]-middle)*(c-1)) atol=1e-6                                                   # positive: trailing edge down
    end
    low,high=points(case(turned(NACA,20.0;height=0.0))),points(case(turned(NACA,20.0;height=0.9)))
    @test low!=high && low[2][1]<high[2][1]+.05 && !isapprox(low[1][1],high[1][1];atol=1e-4)                                # the height of the hinge matters
end

"The distance from a point to a line through nodes, and whether a closed outline contains it."
away(x,y,p)=minimum((u=(x[k+1]-x[k],y[k+1]-y[k]);t=clamp(((p[1]-x[k])*u[1]+(p[2]-y[k])*u[2])/max(u[1]^2+u[2]^2,1e-30),0,1);hypot(x[k]+t*u[1]-p[1],y[k]+t*u[2]-p[2])) for k in 1:length(x)-1)
inside(x,y,p)=isodd(count(k->(j=k==length(x) ? 1 : k+1;(y[k]>p[2])!=(y[j]>p[2]) && p[1]<x[k]+(p[2]-y[k])*(x[j]-x[k])/(y[j]-y[k])),eachindex(x)))

@testset "The control's nose" begin
    x0,y0=points(case(turned(NACA,0.0)))
    for h in (0.0,.1,.25,.4,.5,.8,.9,1.0), angle in (20.0,-20.0,-30.0)
        (angle>0 ? 1-h : h)<C.ROUND-1e-9 && continue                                                                           # refused (below)
        a=case(turned(NACA,angle;height=h))["airfoil"];q=C.nose(a);x,y=points(case(turned(NACA,angle;height=h)));H=q["hinge"];up,low=q["radius_upper"],q["radius_lower"]
        @test low*(1-h)≈up*h atol=1e-9
        @test C.opening_radius(q)==(angle>0 ? up : low)
        R=angle>0 ? low : up;foot=argmin(hypot.(x0.-H[1],y0.-H[2]).+1e3*((y0.>H[2]).==(angle>0)));b=atan(y0[foot]-H[2],x0[foot]-H[1])   # the larger nose, from its foot on the undeflected section to its foremost point, turned
        out=maximum(away(x,y,p)*!inside(x,y,p) for p in ((H[1]+R*cos(t),H[2]+R*sin(t)) for t in range(b,angle>0 ? -pi : pi;length=100).-deg2rad(angle)))
        @test q["cut_back"]==(R>C.opening_radius(q) && out>1e-4) && (out<1e-5 || out>1e-3)                                  # it is cut back when it would come out of the section, and only then
        @test q["cut_back"] || !((h,angle) in ((.1,-20.),(.25,-30.),(.9,20.)));@test !q["cut_back"] || !((h,angle) in ((.4,-30.),(.25,-20.),(.5,20.)))
        for (side,r,opens) in (("nose_upper",up,angle>0),("nose_lower",low,angle<0))
            p=q[side];(r<1e-6 || q["cut_back"] && !opens) && (@test isempty(p["x"]);continue)                              # a nose that is cut back is not drawn
            share=[abs(rem(atand(p["y"][k]-H[2],p["x"][k]-H[1])-atand(p["y"][1]-H[2],p["x"][1]-H[1]),360,RoundNearest)) for k in eachindex(p["x"])]
            n=isempty(q[side=="nose_upper" ? "nose_lower" : "nose_upper"]["x"]) ? length(share) : count(<=(abs(angle)+1e-6),share)
            @test n>2 && all(abs(hypot(a-H[1],b-H[2])-r)<1e-12 for (a,b) in zip(p["x"][1:n],p["y"][1:n]))                  # the drawn nose is the circle; with a circle on both sides, through what the turn shows of it
            @test all(inside(x,y,v) || away(x,y,v)<1e-5 for v in zip(p["x"],p["y"]))                                       # it never comes out of the turned section
            opens && @test away(x,y,(p["x"][1],p["y"][1]))<5e-6                                                              # and ends on the control's surface on the side that opens
        end
        u,l=q["nose_upper"],q["nose_lower"]                                                                                  # the two sides of the drawn nose meet, without a corner
        isempty(u["x"]) || isempty(l["x"]) || (w=collect(zip(vcat(u["x"],reverse(l["x"])[2:end]),vcat(u["y"],reverse(l["y"])[2:end])));
            @test hypot(u["x"][end]-l["x"][end],u["y"][end]-l["y"][end])<1e-12;
            bends=[rem(atand(w[i+1][2]-w[i][2],w[i+1][1]-w[i][1])-atand(w[i][2]-w[i-1][2],w[i][1]-w[i-1][1]),360,RoundNearest) for i in 2:length(w)-1];@test 0<minimum(bends)<maximum(bends)<13) # and bulge out everywhere
        r=C.opening_radius(q);@test r>.005 && arc(x,y,H,r,angle)==C.ARC                                                      # the outline shows that nose, whatever the height of the hinge
        bend=[atand((x[i]-x[i-1])*(y[i+1]-y[i])-(y[i]-y[i-1])*(x[i+1]-x[i]),(x[i]-x[i-1])*(x[i+1]-x[i])+(y[i]-y[i-1])*(y[i+1]-y[i])) for i in 2:length(x)-1 if abs(x[i]-H[1])<.12]
        @test maximum(bend)<abs(angle)/C.ARC+.3                                                                              # and has no corner that sticks out
    end
    @test C.nose(NACA)===nothing
    said(angle,h)=C.words(C.nose(case(turned(NACA,angle;height=h))["airfoil"]))
    @test said(20.0,.5)=="nose round about the hinge, radius 3.143 % c"
    @test occursin("on the upper side, which opens",said(20.0,.25)) && !occursin("cut back",said(20.0,.25)) && endswith(said(-20.0,.25),"on the lower side, which opens") && endswith(said(-30.0,.25),"which opens; this turn needs the nose cut back on the other side")
    @test occursin("% c on the upper side, ",said(0.0,.25)) && endswith(said(0.0,1.0),"on the lower")
end

module Mesher; include(joinpath(Main.REPOSITORY,"solvers","pbcav_s1030","src","cmesh","cmesh_gen.jl")); end
@testset "The curve through the outline" begin                                                                              # the panel codes and the mesh generator each draw a smooth curve through its nodes
    JX=C.JX;G=Mesher.CMeshGen
    function check(foil,exact,h,angle,height,x0=0.)
        x,y=C.outline(foil,Dict("hinge"=>h,"angle_deg"=>angle,"height"=>height));xh=minimum(foil.x)+h*(maximum(foil.x)-minimum(foil.x))
        e=JX.deflect_flap(exact,xh,angle;arc=:tangent,yhinge=height,narc=600,merge=.1);n=argmin(e.x);sides=((e.x[1:n],e.y[1:n]),(e.x[n:end],e.y[n:end]))
        s,xs,ys=JX._geom_spline(x,y);l=G._arclen(x,y);off=0.;turn=0.
        for i in 1:length(x)-1;(abs(x[i]-xh)<.1 && x[i]>x0) || continue;side=sides[i<argmin(x) ? 1 : 2]
            for u in (.25,.5,.75);t=s[i]+u*(s[i+1]-s[i]);off=max(off,away(side...,(JX._seval(t,x,xs,s),JX._seval(t,y,ys,s))),away(side...,G._cr_eval(x,y,l,l[i]+u*(l[i+1]-l[i]))));end;end
        @test off<1e-5                                                                                                      # both within a thousandth of a percent of the chord, the corner included
        @test minimum(hypot.(diff(x),diff(y)))>2e-6                                                                         # and no node on its neighbour
    end
    for (id,h,angle,height) in ((2412,.75,20.,.5),(12,.75,-30.,.5),(4415,.9,40.,.5),(2412,.75,-20.,.1),(9,.4,-40.,1.),(2412,.75,1.5,.5),(2412,.75,20.,.9),
            (2412,.75,-20.,.0005),(2412,.75,20.,.9995),(9,.8,-30.,.01),(4415,.75,40.,.95),(2412,.75,-60.,.05))              # with noses down to a few hundred-thousandths of the chord
        check(JX.naca4_airfoil(id;n=C.NODES),JX.naca4_airfoil(id;n=16001),h,angle,height)
    end
    X=0:.05:1;yt(v)=.6*(.2969sqrt(v)-.1260v-.3516v^2+.2843v^3-.1036v^4)*(v<1);few=JX.Airfoil("few",[reverse(X);X[2:end]],[yt.(reverse(X));-yt.(X[2:end])])
    many=JX.Airfoil("many",C.refined(few.x,few.y;nodes=16001)...)
    w=[parse.(Float64,split(l)) for l in readlines(joinpath(REPOSITORY,"studies","high_lift_20261228","sections","gaw1.dat")) if length(split(l))==2 && all(!isnothing,tryparse.(Float64,split(l)))]
    far=JX.Airfoil("GA(W)-1",first.(w),last.(w));fine=JX.Airfoil("fine",C.refined(far.x,far.y;nodes=16001)...)                # 401 points, but 2 % of the chord apart at the rear: 0.01 % off there without nodes between them
    for (h,angle) in ((.9,40.),(.8,20.),(.75,-20.));check(far,fine,h,angle,.5);end
    for (h,angle,height) in ((.75,20.,0.),(.75,-40.,1.),(.4,20.,0.),(.95,-40.,1.));check(few,many,h,angle,height);end          # a point of the section exactly at a hinge on the surface that closes: the corner is there
    flapped(n)=(g=JX.naca4_airfoil(2412;n);JX.deflect_flap(g,minimum(g.x)+.7,15.;arc=:tangent,narc=n>1000 ? 600 : 24,merge=.1))
    for angle in (20.,-30.);check(flapped(C.NODES),flapped(16001),.8,angle,.5,.72);end                                        # a section with a corner of its own just ahead of the hinge
end

@testset "The request" begin
    c=case(turned(NACA,20.0));foil=c["airfoil"]
    @test foil["kind"]=="dat" && occursin("2412",foil["id"]) && occursin("+20 deg",foil["id"]) && foil["base"]==NACA && foil["control"]==Dict("hinge"=>.75,"angle_deg"=>20.0,"height"=>.5)
    @test c["flow"]["lowspeed_hinge"]==C.nose(foil)["hinge"][1]                                                              # where the hinge is, not its share of the chord: they differ on a section that does not start at 0
    again=case(foil);@test again["airfoil"]==foil                                                                           # a checked request passes the check again unchanged
    @test points(case(merge(foil,Dict("coordinates"=>Dict("x"=>[1,.5,0,.5,1],"y"=>[0,.1,0,-.1,0])))))==points(c)            # its outline is always made from the section and the control
    @test !any(k->startswith(k,"lowspeed_hinge"),keys(case(NACA)["flow"])) && !any(k->startswith(k,"lowspeed_hinge"),keys(case(NACA;flow=Dict(k=>.6 for k in A.CFDBackend.LOWSPEED_HINGE_KEYS))["flow"])) # never the user's own key
    @test case(NACA)["airfoil"]==NACA                                                                                       # a plain request is what it was
    x=[.5(1+cos(pi*k/40)) for k in 0:80];y=[.06sinpi(k/40)*(1-.5cospi(k/40)) for k in 0:80]
    own=Dict("kind"=>"dat","id"=>"own.dat","coordinates"=>Dict("x"=>x,"y"=>y));t=case(turned(own,15.0))["airfoil"]
    @test t["id"]=="own control +15 deg at 0.75c.dat" && t["base"]["coordinates"]==A.AirfoilJXBackend.study_coordinates(own["coordinates"])
    for backends in (["jxfoil"],["xfoil"],["xfoil","lowspeed"]);@test case(turned(NACA,5.0);backends)["airfoil"]["kind"]=="dat";end
    r=A.AirfoilJXBackend.resolve_airfoil(foil).airfoil;@test (r.x,r.y)==points(c)                                           # and the panel methods get the same outline
end

@testset "The low-speed mesh" begin
    knobs(foil,flow)=(c=case(foil;flow);ls=A.CFDBackend.lowspeed_configuration(c["flow"]);(ls,A.CFDBackend._lowspeed_ch_knobs(merge(ls,Dict("dn1"=>3e-5)),0.0025)))
    g=A.AirfoilJXBackend.JXfoil.naca4_airfoil(2412;n=401);moved(dx)=Dict("kind"=>"dat","id"=>"moved.dat","coordinates"=>Dict("x"=>g.x.+dx,"y"=>copy(g.y)))
    for (dx,hinge,angle) in ((0.,.75,20.),(0.,.75,-30.),(.1,.95,20.),(-.3,.4,-20.))                                          # the mesh is told where the corner is, and the hinge; also on a section that does not lie between 0 and 1
        foil=turned(moved(dx),angle;hinge);x,y=points(case(foil));_,kn=knobs(foil,Dict("lowspeed_resolution"=>"standard"));h=parse.(Float64,split(kn["PB_MESH_HINGE"],','))
        bend(i)=atand((x[i]-x[i-1])*(y[i+1]-y[i])-(y[i]-y[i-1])*(x[i+1]-x[i]),(x[i]-x[i-1])*(x[i+1]-x[i])+(y[i]-y[i-1])*(y[i+1]-y[i]))
        k=argmin(i->bend(i),[i for i in 2:length(x)-1 if abs(x[i]-h[1])<.1]);opens,closes=angle>0 ? (5,6) : (6,5)
        @test length(h)==6 && abs(h[closes]-x[k])<1e-9 && h[opens]==h[1] && abs(h[1]-dx-hinge)<1e-3
    end
    for angle in (20.0,-20.0)                                                                                                # a small nose gets shorter intervals, on the side where it shows
        q=C.nose(case(turned(NACA,angle;hinge=.92))["airfoil"]);r=C.opening_radius(q);@test r/20<1e-3
        ls,kn=knobs(turned(NACA,angle;hinge=.92),Dict("lowspeed_resolution"=>"standard"));h=parse.(Float64,split(kn["PB_MESH_HINGE"],','))
        @test ls["hinge_radius"]≈sign(angle)*r;@test (angle>0 ? h[2:3] : h[[3,2]])≈[2r/20,2e-3] rtol=2e-3
    end
    for (resolution,ds,level) in (("standard",1e-3,1),("fine",5e-4,2))
        ls,kn=knobs(turned(NACA,20.0),Dict("lowspeed_resolution"=>resolution));plain,_=knobs(NACA,Dict("lowspeed_resolution"=>resolution))
        @test split(kn["PB_MESH"],',')[[1,5]]==["192","680"] && split(plain["mesh"],',')[5]=="80" && !haskey(plain,"hinge")
        xh=C.nose(case(turned(NACA,20.0))["airfoil"])["hinge"][1];h=parse.(Float64,split(kn["PB_MESH_HINGE"],','));@test ls["hinge"]==xh && abs(h[1]-xh)<1e-6 && h[2]==h[3]==ds*2^level && h[4]==.08 # the interval holds on the finished mesh
        @test kn["PB_MESH_LEVEL"]==string(level)
    end
    sharp(resolution)=split(A.CFDBackend.lowspeed_configuration(merge(case(turned(NACA,20.0))["flow"],Dict("lowspeed_topology"=>"sharp","lowspeed_resolution"=>resolution)))["mesh"],',')[[1,5]]
    @test sharp("standard")==["384","680"] && sharp("fine")==["640","1300"]                                                  # a closed trailing edge: the finest wall takes more smoothing
    small=[first(knobs(foil,Dict("lowspeed_resolution"=>"smoke"))) for foil in (turned(NACA,20.0),NACA)];@test small[1]["mesh"]==small[2]["mesh"] && haskey(small[1],"hinge") # the test mesh keeps its few sweeps
end

@testset "A mesh that fails a check is not run" begin                                                                       # on a closed trailing edge too, whose worker used to go on; the real worker, about a minute
    x=[.5(1+cos(pi*k/80)) for k in 0:160];y=[.09*5*(.2969sqrt(v)-.1260v-.3516v^2+.2843v^3-.1036v^4)*(k<82 ? 1 : -1) for (k,v) in enumerate(x)];y[[1,end]].=0
    foil=Dict("kind"=>"dat","id"=>"closed.dat","coordinates"=>Dict("x"=>x,"y"=>y));B=A.CFDBackend
    out=mktempdir(SCRATCH);c=case(turned(foil,60.0);flow=Dict("lowspeed_resolution"=>"standard","lowspeed_wall_cap_s"=>60));px,py=points(c)
    c["airfoil"]["path"]=joinpath(out,"airfoil.dat");open(io->(println(io,"closed");foreach((a,b)->println(io,a," ",b),px,py)),c["airfoil"]["path"],"w")
    r=B.run_case(c,"lowspeed",out);@test r["status"]=="failed";err=only(r["points"])["error"];println(err)
    @test occursin("The run was not started: this section's mesh is outside the quality limits",err) && occursin("lean of a cell face",err)
    logs=[joinpath(r,f) for (r,_,fs) in walkdir(out) for f in fs if f=="solver.log"];text=read(only(logs),String)
    @test occursin("MESH CHECKS FAILED",text) && !occursin("PB FREEAIR START",text) && occursin("MESH_READY",text)          # the page still gets the mesh to show
end

@testset "What is refused" begin
    for (control,text) in ((Dict("hinge"=>.3,"angle_deg"=>5),"hinge must lie"),(Dict("hinge"=>.75,"angle_deg"=>70),"angle must lie"),(Dict("hinge"=>.75),"angle_deg must be a number"),
            (Dict("angle_deg"=>5,"height"=>2),"hinge height"),(Dict("angle_deg"=>5,"height"=>1),"no round nose: its hinge lies on the upper"),(Dict("angle_deg"=>-5,"height"=>0),"no round nose: its hinge lies on the lower"),(Dict("angle_deg"=>.5,"height"=>.95),"must be at most 0.9"),(Dict("angle_deg"=>5,"gap"=>.01),"hinge, angle_deg and height only"),(Dict("angle_deg"=>true),"must be a number"),("20","must be a map"))
        @test occursin(text,message(()->case(merge(NACA,Dict("control"=>control)))))
    end
    for backends in (["transonic"],["lbm"],["jxfoil","transonic"]);@test occursin("available with the low-speed CFD",message(()->case(turned(NACA,5.0);backends,flow=Dict("mach"=>.2))));end
    @test occursin("not both",message(()->case(turned(NACA,5.0);flow=Dict("gurney_height"=>.01,"gurney_mode"=>"lower"))))
    @test occursin("streamline-aligned",message(()->case(turned(NACA,5.0);flow=Dict("cfd_streamline_align"=>true))))
    @test occursin("without a control",message(()->case(Dict("kind"=>"dat","id"=>"x.dat","control"=>Dict("angle_deg"=>5),"base"=>turned(NACA,5.0)))))
    @test case(turned(NACA,5.0);backends=["transonic"],flow=Dict("mach"=>.2),geometry_only=true)["airfoil"]["kind"]=="dat"    # the outline can always be drawn
end

@testset "A saved study" begin
    path=joinpath(A.AIRFOIL_STUDY_DIR,"turned.ludwig-study");mkpath(dirname(path));c=case(turned(NACA,20.0))
    A._study_save(Dict("path"=>path,"request"=>Dict("airfoil"=>turned(NACA,20.0),"backends"=>["lowspeed"],"flow"=>Dict("reynolds"=>3e6,"alpha_deg"=>2.0))))
    s=A._study_load(path)["study"]["request"]["airfoil"]
    @test s["base"]==NACA && s["control"]["angle_deg"]==20 && (s["coordinates"]["x"],s["coordinates"]["y"])==points(c)
    # A study from before the nose in view had to be round opens with the hinge moved, its outline made again, and a note; only a run is refused.
    saved=A.JSON3.read(read(path,String),Dict{String,Any});saved["request"]["flow"]["lowspeed_march"]="steady"      # (a study without it gets a note of its own)
    function older(angle,height,shape)
        study=deepcopy(saved);study["request"]["airfoil"]["control"]=Dict("hinge"=>.75,"angle_deg"=>angle,"height"=>height)
        study["geometry"]["x"],study["geometry"]["y"]=shape;write(path,A.JSON3.write(study));A._study_load(path)
    end
    before(angle,height)=C.outline(C.section(NACA),Dict("hinge"=>.75,"angle_deg"=>angle,"height"=>height))
    for (angle,height,now) in ((20.0,1.0,.9),(20.0,.95,.9),(-20.0,0.0,.1))
        o=older(angle,height,before(angle,height));foil=o["study"]["request"]["airfoil"];again=points(case(turned(NACA,angle;height=now)))
        @test foil["control"]["height"]==now && (foil["coordinates"]["x"],foil["coordinates"]["y"])==again && (o["study"]["geometry"]["x"],o["study"]["geometry"]["y"])==again
        @test length(o["notes"])==1 && occursin("no round nose: it now lies at $now",o["message"])
    end
    beside=deepcopy.(points(c));beside[2][100]+=1e-3
    o=older(20.0,.5,beside);@test (o["study"]["geometry"]["x"],o["study"]["geometry"]["y"])==points(c) && occursin("made again",only(o["notes"]))                 # an outline made by an earlier version
    # but not another shape: another height, another section, the other direction, another section with a hinge that moves; nor a control without its section
    other=let s=C.section(Dict("kind"=>"naca4","id"=>"0012"));C.outline(s,Dict("hinge"=>.75,"angle_deg"=>20.0,"height"=>.5));end
    for (angle,height,shape) in ((20.0,.5,before(20.0,.4)),(20.0,.5,other),(-20.0,.5,points(c)),(20.0,1.0,other));@test_throws ArgumentError older(angle,height,shape);end
    alone=deepcopy(saved);delete!(alone["request"]["airfoil"],"base");write(path,A.JSON3.write(alone));@test_throws ArgumentError A._study_load(path)
    @test C.gap(points(c),points(c))<1e-15 && isapprox(C.gap(points(c),points(c).|>v->v.+1e-3),sqrt(2)*1e-3;rtol=.5)
    @test isempty(older(20.0,.5,points(c))["notes"]) && isempty(older(-20.0,1.0,before(-20.0,1.0))["notes"])
    @test_throws ArgumentError older(20.0,2.0,points(c))
    plain=deepcopy(saved);plain["request"]["airfoil"]=deepcopy(NACA);write(path,A.JSON3.write(plain));@test_throws ArgumentError A._study_load(path)                # a section without a control still has to match
end
