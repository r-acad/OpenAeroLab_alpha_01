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
        @test count(r->abs(r-q["radius_upper"])<1e-6,radius)==C.ARC+1                                                       # the side that opens follows the control's nose
        bend=[atand((x[i]-x[i-1])*(y[i+1]-y[i])-(y[i]-y[i-1])*(x[i+1]-x[i]),(x[i]-x[i-1])*(x[i+1]-x[i])+(y[i]-y[i-1])*(y[i+1]-y[i])) for i in 2:length(x)-1]
        near=[bend[i-1] for i in 2:length(x)-1 if abs(x[i]-hinge)<.12]
        @test maximum(near)<abs(angle)/C.ARC+.3 && count(<(-1.5),near)==1 && abs(minimum(near)+abs(angle))<1.5                # without a corner; the one corner is where the control enters the fixed part
        @test y[1]-y0[1]≈(-(x0[1]-hinge)*s+(y0[1]-middle)*(c-1)) atol=1e-6                                                   # positive: trailing edge down
    end
    low,high=points(case(turned(NACA,20.0;height=0.0))),points(case(turned(NACA,20.0;height=1.0)))
    @test low!=high && low[2][1]<high[2][1]+.05 && !isapprox(low[1][1],high[1][1];atol=1e-4)                                # the height of the hinge matters
end

@testset "The control's nose" begin
    for (h,share) in ((0.0,0.0),(.5,.5),(1.0,1.0),(.25,.25)), angle in (20.0,-30.0)
        a=case(turned(NACA,angle;height=h))["airfoil"];q=C.nose(a);x,y=points(case(turned(NACA,angle;height=h)));H=q["hinge"]
        @test q["radius_lower"]*(1-share)≈q["radius_upper"]*share atol=1e-9
        @test C.opening_radius(q)==(angle>0 ? q["radius_upper"] : q["radius_lower"])
        for (side,r) in (("nose_upper",q["radius_upper"]),("nose_lower",q["radius_lower"]))
            p=q[side];r<1e-6 && (@test isempty(p["x"]);continue)
            @test all(abs(hypot(a-H[1],b-H[2])-r)<1e-12 for (a,b) in zip(p["x"],p["y"]))                                   # the drawn nose is the circle
            @test minimum(hypot(p["x"][1]-u,p["y"][1]-v) for (u,v) in zip(x,y))<1e-6 || (angle>0)==(side=="nose_lower")      # and ends on the control's surface, where that is in view
        end
    end
    @test C.nose(NACA)===nothing
end

@testset "The curve through the outline" begin                                                                              # the meshes and the panel codes draw a smooth curve through its nodes
    JX=C.JX;away(E,p)=minimum(((a,b)=(E[k],E[k+1]);u=(b[1]-a[1],b[2]-a[2]);t=clamp(((p[1]-a[1])*u[1]+(p[2]-a[2])*u[2])/max(u[1]^2+u[2]^2,1e-30),0,1);hypot(a[1]+t*u[1]-p[1],a[2]+t*u[2]-p[2])) for k in 1:length(E)-1)
    for (id,h,angle,height) in ((2412,.75,20.,.5),(12,.75,-30.,.5),(4415,.9,40.,.5),(2412,.75,-20.,0.),(9,.4,-40.,1.),(2412,.75,1.5,.5))
        foil=JX.naca4_airfoil(id;n=C.NODES);x,y=C.outline(foil,Dict("hinge"=>h,"angle_deg"=>angle,"height"=>height));xh=minimum(foil.x)+h*(maximum(foil.x)-minimum(foil.x))
        e=JX.deflect_flap(JX.naca4_airfoil(id;n=16001),xh,angle;arc=:tangent,yhinge=height,narc=400,merge=.1);E=collect(zip(e.x,e.y));s,xs,ys=JX._geom_spline(x,y)
        off=[away(E,(JX._seval(t,x,xs,s),JX._seval(t,y,ys,s))) for i in 1:length(x)-1 if abs(x[i]-xh)<.1 for t in s[i].+(.25,.5,.75).*(s[i+1]-s[i])]
        @test maximum(off)<1e-5                                                                                             # rounded by less than a thousandth of a percent of the chord, corners included
    end
end

@testset "The request" begin
    c=case(turned(NACA,20.0));foil=c["airfoil"]
    @test foil["kind"]=="dat" && occursin("2412",foil["id"]) && occursin("+20 deg",foil["id"]) && foil["base"]==NACA && foil["control"]==Dict("hinge"=>.75,"angle_deg"=>20.0,"height"=>.5)
    @test c["flow"]["lowspeed_hinge"]==.75
    again=case(foil);@test again["airfoil"]==foil                                                                           # a checked request passes the check again unchanged
    @test points(case(merge(foil,Dict("coordinates"=>Dict("x"=>[1,.5,0,.5,1],"y"=>[0,.1,0,-.1,0])))))==points(c)            # its outline is always made from the section and the control
    @test !haskey(case(NACA)["flow"],"lowspeed_hinge") && !haskey(case(NACA;flow=Dict("lowspeed_hinge"=>.6,"lowspeed_hinge_radius"=>.1))["flow"],"lowspeed_hinge") # never the user's own key
    @test case(NACA)["airfoil"]==NACA                                                                                       # a plain request is what it was
    x=[.5(1+cos(pi*k/40)) for k in 0:80];y=[.06sinpi(k/40)*(1-.5cospi(k/40)) for k in 0:80]
    own=Dict("kind"=>"dat","id"=>"own.dat","coordinates"=>Dict("x"=>x,"y"=>y));t=case(turned(own,15.0))["airfoil"]
    @test t["id"]=="own control +15 deg at 0.75c.dat" && t["base"]["coordinates"]==A.AirfoilJXBackend.study_coordinates(own["coordinates"])
    for backends in (["jxfoil"],["xfoil"],["xfoil","lowspeed"]);@test case(turned(NACA,5.0);backends)["airfoil"]["kind"]=="dat";end
    r=A.AirfoilJXBackend.resolve_airfoil(foil).airfoil;@test (r.x,r.y)==points(c)                                           # and the panel methods get the same outline
end

@testset "The low-speed mesh" begin
    knobs(foil,flow)=(c=case(foil;flow);ls=A.CFDBackend.lowspeed_configuration(c["flow"]);(ls,A.CFDBackend._lowspeed_ch_knobs(merge(ls,Dict("dn1"=>3e-5)),0.0025)))
    for angle in (20.0,-20.0)                                                                                                # a small nose gets shorter intervals, on the side where it shows
        q=C.nose(case(turned(NACA,angle;hinge=.92))["airfoil"]);r=C.opening_radius(q);@test r/20<1e-3
        ls,kn=knobs(turned(NACA,angle;hinge=.92),Dict("lowspeed_resolution"=>"standard"));h=parse.(Float64,split(kn["PB_MESH_HINGE"],','))
        @test ls["hinge_radius"]≈sign(angle)*r;@test (angle>0 ? h[2:3] : h[[3,2]])≈[2r/20,2e-3] rtol=2e-3
    end
    for (resolution,ds,level) in (("standard",1e-3,1),("fine",5e-4,2))
        ls,kn=knobs(turned(NACA,20.0),Dict("lowspeed_resolution"=>resolution));plain,_=knobs(NACA,Dict("lowspeed_resolution"=>resolution))
        @test ls["hinge"]==.75 && split(ls["mesh"],',')[5]=="640" && split(plain["mesh"],',')[5]=="80" && !haskey(plain,"hinge")
        h=parse.(Float64,split(kn["PB_MESH_HINGE"],','));@test h[1]==.75 && h[2]==h[3]==ds*2^level && h[4]==.08              # the interval holds on the finished mesh
        @test kn["PB_MESH_LEVEL"]==string(level)
    end
end

@testset "What is refused" begin
    for (control,text) in ((Dict("hinge"=>.3,"angle_deg"=>5),"hinge must lie"),(Dict("hinge"=>.75,"angle_deg"=>70),"angle must lie"),(Dict("hinge"=>.75),"angle_deg must be a number"),
            (Dict("angle_deg"=>5,"height"=>2),"hinge height"),(Dict("angle_deg"=>5,"gap"=>.01),"hinge, angle_deg and height only"),(Dict("angle_deg"=>true),"must be a number"),("20","must be a map"))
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
end
