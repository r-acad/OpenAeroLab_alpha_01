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
    middle=(height(x0,y0,hinge,true)+height(x0,y0,hinge,false))/2;thick=height(x0,y0,hinge,true)-height(x0,y0,hinge,false)
    for angle in (10.0,20.0,-15.0,40.0)
        x,y=points(case(turned(NACA,angle)));c,s=cosd(angle),sind(angle)
        back(px,py)=(hinge+(px-hinge)*c-(py-middle)*s,middle+(px-hinge)*s+(py-middle)*c)                                        # a node of the control turned back
        for i in (1,length(x)); bx,by=back(x[i],y[i]);j=i==1 ? 1 : length(x0);@test hypot(bx-x0[j],by-y0[j])<1e-6;end     # both corners of the trailing edge turn as one
        @test hypot(x[1]-x[end],y[1]-y[end])≈hypot(x0[1]-x0[end],y0[1]-y0[end]) atol=1e-12                               # its thickness is kept
        @test all(abs(height(x,y,at,up)-height(x0,y0,at,up))<1e-5 for at in (.02,.3,.6) for up in (true,false))           # and the section ahead of the hinge
        radius=[hypot(x[i]-hinge,y[i]-middle) for i in eachindex(x) if abs(x[i]-hinge)<.6thick && (y[i]>middle)==(angle>0)]
        @test count(r->abs(r-thick/2)<.02thick,radius)>=8                                                                  # the side that opens is closed by an arc about the hinge
        @test y[1]-y0[1]≈(-(x0[1]-hinge)*s+(y0[1]-middle)*(c-1)) atol=1e-6                                                   # positive: trailing edge down
    end
    low,high=points(case(turned(NACA,20.0;height=0.0))),points(case(turned(NACA,20.0;height=1.0)))
    @test low!=high && low[2][1]<high[2][1]+.05 && !isapprox(low[1][1],high[1][1];atol=1e-4)                                # the height of the hinge matters
end

@testset "The request" begin
    c=case(turned(NACA,20.0));foil=c["airfoil"]
    @test foil["kind"]=="dat" && occursin("2412",foil["id"]) && occursin("+20 deg",foil["id"]) && foil["base"]==NACA && foil["control"]==Dict("hinge"=>.75,"angle_deg"=>20.0,"height"=>.5)
    @test c["flow"]["lowspeed_hinge"]==.75
    again=case(foil);@test again["airfoil"]==foil                                                                           # a checked request passes the check again unchanged
    @test points(case(merge(foil,Dict("coordinates"=>Dict("x"=>[1,.5,0,.5,1],"y"=>[0,.1,0,-.1,0])))))==points(c)            # its outline is always made from the section and the control
    @test !haskey(case(NACA)["flow"],"lowspeed_hinge") && !haskey(case(NACA;flow=Dict("lowspeed_hinge"=>.6))["flow"],"lowspeed_hinge") # never the user's own key
    @test case(NACA)["airfoil"]==NACA                                                                                       # a plain request is what it was
    x=[.5(1+cos(pi*k/40)) for k in 0:80];y=[.06sinpi(k/40)*(1-.5cospi(k/40)) for k in 0:80]
    own=Dict("kind"=>"dat","id"=>"own.dat","coordinates"=>Dict("x"=>x,"y"=>y));t=case(turned(own,15.0))["airfoil"]
    @test t["id"]=="own control +15 deg at 0.75c.dat" && t["base"]["coordinates"]==A.AirfoilJXBackend.study_coordinates(own["coordinates"])
    for backends in (["jxfoil"],["xfoil"],["xfoil","lowspeed"]);@test case(turned(NACA,5.0);backends)["airfoil"]["kind"]=="dat";end
    r=A.AirfoilJXBackend.resolve_airfoil(foil).airfoil;@test (r.x,r.y)==points(c)                                           # and the panel methods get the same outline
end

@testset "The low-speed mesh" begin
    knobs(foil,flow)=(c=case(foil;flow);ls=A.CFDBackend.lowspeed_configuration(c["flow"]);(ls,A.CFDBackend._lowspeed_ch_knobs(merge(ls,Dict("dn1"=>3e-5)),0.0025)))
    for (resolution,ds,level) in (("standard",1e-3,1),("fine",5e-4,2))
        ls,kn=knobs(turned(NACA,20.0),Dict("lowspeed_resolution"=>resolution));plain,_=knobs(NACA,Dict("lowspeed_resolution"=>resolution))
        @test ls["hinge"]==.75 && split(ls["mesh"],',')[5]=="320" && split(plain["mesh"],',')[5]=="80" && !haskey(plain,"hinge")
        h=parse.(Float64,split(kn["PB_MESH_HINGE"],','));@test h[1]==.75 && h[2]==h[3]==ds*2^level && h[4]==.1              # the interval holds on the finished mesh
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
