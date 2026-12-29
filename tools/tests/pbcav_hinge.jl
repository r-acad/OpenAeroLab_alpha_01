using Test,Printf,KernelAbstractions
const ROOT=normpath(joinpath(@__DIR__,"..",".."))
include(joinpath(ROOT,"solvers","pbcav_s1030","src","pbcav","PBCav.jl"))
const G=PBCav.CMeshGen

# A NACA 0009 (closed edge) with its last quarter turned down by `d` degrees about (0.75,0): a sharp corner below, an arc above.
# `te`: thickness of the trailing edge.
function flapped(path,d;te=0.)
    yt(x)=5*0.09*(.2969sqrt(x)-.1260x-.3516x^2+.2843x^3-.1036x^4)+te*x/2
    x=[(1+cos(pi*k/160))/2 for k in 0:160];r=yt(.75);c,s=cosd(d),sind(d);turn(p)=(.75+(p[1]-.75)*c+p[2]*s,-(p[1]-.75)*s+p[2]*c)
    up=[(q,q==1 ? te/2 : yt(q)) for q in x];lo=[(q,-p) for (q,p) in reverse(up)]
    arc=[(.75+r*sind(a),r*cosd(a)) for a in range(d,0;length=12)]
    main_up=[p for p in up if p[1]<.749];main_lo=[p for p in lo if p[1]<.735]
    flap_up=[turn(p) for p in up if p[1]>.751];flap_lo=[turn(p) for p in lo if p[1]>.765]
    d==0 && (arc=[];main_lo=[p for p in lo if p[1]<.75];flap_lo=[p for p in lo if p[1]>=.75])
    open(path,"w") do io;println(io,"flapped");for (a,b) in vcat(flap_up,arc,main_up,main_lo[2:end],flap_lo);@printf(io,"%.15f %.15f\n",a,b);end;end
    path
end
mesh(foil,more...)=(k=PBCav.read_knobs(merge(Dict("PB_DOMAIN"=>"freeair","PB_FOIL"=>foil,"PB_MESH_TE_BASE"=>"0","PB_MESH"=>"192,96,3e-5,1.18,80,48","PB_MESH_LE_DS"=>"5e-4"),Dict(more...)));PBCav.cblocks(PBCav.generate_v1(PBCav.mesh_call(k...))))
wall(b)=(w=b.NIW+1:b.NIW+b.NIF+1;(b.X[w,1],b.Y[w,1]))
steps(b)=((x,y)=wall(b);hypot.(diff(x),diff(y)))
near(b,side)=((x,_)=wall(b);d=steps(b);n=argmin(x);r=side==:lower ? (1:n-1) : (n:length(d));minimum(d[k] for k in r if .72<x[k]<.78))

@testset "The wall cells drawn together at a hinge" begin
    mktempdir() do dir
        f=flapped(joinpath(dir,"d20.dat"),20.);b0=mesh(f);b=mesh(f,"PB_MESH_HINGE"=>"0.75,0.002,0.005,0.1")
        @test .8*.002<near(b,:upper)<1.15*.002 && .8*.005<near(b,:lower)<1.15*.005 && near(b0,:upper)>.008
        d=steps(b);r=max.(d[2:end]./d[1:end-1],d[1:end-1]./d[2:end]);@test maximum(r)<1.2                # no jump from cell to cell
        x,_=wall(b);n=argmin(x);@test isodd(n) && isapprox(d[n-1],d[n];rtol=.12)                         # the nose on an even interval, both sides alike there
        d0=steps(b0);@test length(d)>length(d0)==192 && (length(d)-192)%32==0 && .85<d[n]/minimum(d0)<1.02 # the cells the hinge needs are added; the nose keeps its spacing
        @test wall(b)[1][1]==wall(b0)[1][1] && wall(b)[2][end]==wall(b0)[2][end]                         # the trailing edge in place
        m=PBCav.build_faces(PBCav.freeair_blocks(b));w=argmax(m.theta);m0=PBCav.build_faces(PBCav.freeair_blocks(b0));@printf("smallest cell %.2e, largest angle %.1f at (%.3f, %+.3f); without the hinge %.1f\n",minimum(m.vol),m.theta[w],m.xf[w],m.yf[w],maximum(m0.theta));@test minimum(m.vol)>0 && maximum(m.theta)<maximum(m0.theta)+1         # the wake of this small mesh is what it was
        @test maximum(m.theta[q] for q in 1:m.nf if hypot(m.xf[q]-.75,m.yf[q])<.1)<60                     # and the cells about the hinge are sound
        up=flapped(joinpath(dir,"d0.dat"),0.);s=mesh(up,"PB_MESH_HINGE"=>"0.75,0.002,0.002,0.1");x,y=wall(s)
        @test maximum(abs.(x.-reverse(x)))<1e-6 && maximum(abs.(y.+reverse(y)))<1e-6                     # a symmetric section keeps its symmetry
        a=mesh(f,"PB_MESH_HINGE"=>"");@test a.X==b0.X && a.Y==b0.Y                                       # empty: the mesh as before
    end
end
@testset "The same behind a thick trailing edge" begin
    mktempdir() do dir
        f=flapped(joinpath(dir,"t20.dat"),20.;te=.004);th=("PB_MESH"=>"256,96,3e-5,1.18,80,64","PB_MESH_LE_DS"=>"0","PB_MESH_TE_BASE"=>"6","PB_MESH_TE_DS"=>"5e-4","PB_MESH_TE_TOPOLOGY"=>"strip")
        b0=mesh(f,th...);b=mesh(f,th...,"PB_MESH_HINGE"=>"0.75,0.002,0.005,0.1");d0=steps(b0);d=steps(b)
        @test .8*.002<near(b,:upper)<1.15*.002 && .8*.005<near(b,:lower)<1.15*.005 && near(b0,:upper)>.004
        @test isapprox(d[1],d0[1];rtol=1e-6) && isapprox(d[end],d0[end];rtol=1e-6) && length(d)>length(d0)   # the trailing-edge cells are what they were
        c=mesh(f,th...,"PB_MESH_TE_DS"=>"0","PB_MESH_TE_BASE"=>"0","PB_MESH_HINGE"=>"","PB_FOIL"=>flapped(joinpath(dir,"c.dat"),0.));e=mesh(f,th...,"PB_MESH_TE_DS"=>"0","PB_MESH_TE_BASE"=>"0","PB_FOIL"=>joinpath(dir,"c.dat"),"PB_MESH_HINGE"=>"0.75,0.002,0.002,0.1")
        @test .8*.002<near(e,:upper)<1.15*.002 && .9<minimum(steps(e)[60:end-60])/minimum(steps(c)[60:end-60])   # the plain cosine spacing takes a hinge too
        r=max.(d[2:end]./d[1:end-1],d[1:end-1]./d[2:end]);r0=max.(d0[2:end]./d0[1:end-1],d0[1:end-1]./d0[2:end]);@printf("thick edge: largest step from cell to cell %.3f, without the hinge %.3f\n",maximum(r),maximum(r0));@test maximum(r)<1.25
        m=PBCav.build_faces(PBCav.freeair_blocks(b));@test minimum(m.vol)>0 && maximum(m.theta[q] for q in 1:m.nf if hypot(m.xf[q]-.75,m.yf[q])<.1)<60
        a=mesh(f,th...,"PB_MESH_HINGE"=>"");@test a.X==b0.X && a.Y==b0.Y
    end
end
@testset "A control turned far, behind a thick trailing edge" begin
    mktempdir() do dir
        th=("PB_MESH"=>"192,128,3e-5,1.10,80,64","PB_MESH_LE_DS"=>"0","PB_MESH_TE_BASE"=>"17","PB_MESH_TE_DS"=>"1.19e-4","PB_MESH_TE_TOPOLOGY"=>"strip","PB_MESH_HINGE"=>"0.75,0.002,0.002,0.1")
        call(f,more...)=(k=PBCav.read_knobs(merge(Dict("PB_DOMAIN"=>"freeair","PB_FOIL"=>f),Dict(th...),Dict(more...)));PBCav.mesh_call(k...))
        say(f)=(p=tempname();r=open(p,"w") do io;redirect_stdout(f,io);end;(r,read(p,String)))
        f=flapped(joinpath(dir,"t20.dat"),20.;te=.004);(b,t)=say(()->PBCav.generate_v1(call(f)));@test !occursin("smoothing",t)      # accepted as asked for: nothing is tried again
        lean(b)=(m=PBCav.build_faces(PBCav.freeair_blocks(b));near=[q for q in 1:m.nf if -1<m.xf[q]<2 && abs(m.yf[q])<1];w=near[argmax(m.theta[near])];(;angle=m.theta[w],x=m.xf[w],y=m.yf[w],vol=minimum(m.vol)))
        g=flapped(joinpath(dir,"t40.dat"),40.;te=.004);(b,t)=say(()->PBCav.generate_v1(call(g)));@test !occursin("smoothing sweeps left cells",t)           # nor at 40 degrees: the mesh lines leave the control at right angles
        s=G.corner_sine_min(b.X,b.Y,1:size(b.X,1)-1,1:size(b.X,2)-1)[1];@test s>=.4
        x=[parse.(Float64,split(l)) for l in readlines(g)[2:end]];up=joinpath(dir,"u40.dat");open(io->(println(io,"up");for p in reverse(x);@printf(io,"%.15f %.15f\n",p[1],-p[2]);end),up,"w") # the same control turned up: the mirror image
        (c,t)=say(()->PBCav.generate_v1(call(up)));@test !occursin("smoothing sweeps left cells",t) && isapprox(G.corner_sine_min(c.X,c.Y,1:size(c.X,1)-1,1:size(c.X,2)-1)[1],s;atol=.02)
        l=lean(PBCav.cblocks(PBCav.generate_v1(call(g,"PB_MESH"=>"192,128,3e-5,1.10,640,64"))));@printf("40 degrees, 640 sweeps: largest angle %.1f at (%.3f, %+.3f)\n",l.angle,l.x,l.y);@test l.vol>0 && l.angle<65   # with the page's sweeps the cells about the section pass the check on the angle (its far outlet is squared later)
        g=flapped(joinpath(dir,"t72.dat"),72.;te=.004);(b,t)=say(()->PBCav.generate_v1(call(g)));print(t);@test occursin("smoothing sweeps left cells",t) # 80 sweeps are refused, more are not
        s=parse(Int,match(r"made with (\d+)",t)[1]);a=PBCav.generate_v1(call(g,"PB_MESH"=>"192,128,3e-5,1.10,$s,64"));@test a.X==b.X && a.Y==b.Y      # and it is the mesh those sweeps make
        @test G.corner_sine_min(b.X,b.Y,1:size(b.X,1)-1,1:size(b.X,2)-1)[1]>=.2
        h=flapped(joinpath(dir,"t80.dat"),80.;te=.004);e=try;say(()->PBCav.generate_v1(call(h)));nothing;catch err;err;end
        @test e isa ArgumentError && occursin("no sound mesh about a control turned this far",e.msg)                                                    # beyond that the refusal says why
    end
end
"The same section with the control's corner as one of its nodes, where the turned lower surface meets the fixed one; `kink`: the height of a small bump in the data just ahead of the trailing edge, or at `at`."
function cornered(path,d;te=0.,kink=0.,at=.99)
    yt(x)=5*0.09*(.2969sqrt(x)-.1260x-.3516x^2+.2843x^3-.1036x^4)+te*x/2+kink*max(0.,1-abs(x-at)/.01);x=[(1+cos(pi*k/160))/2 for k in 0:160];r=yt(.75);c,s=cosd(d),sind(d);turn(p)=(.75+(p[1]-.75)*c+p[2]*s,-(p[1]-.75)*s+p[2]*c)
    a,b=.75,.85;for _ in 1:80;m=(a+b)/2;p=turn((m,-yt(m)));p[2]<-yt(p[1]) ? (b=m) : (a=m);end;m=(a+b)/2;p=turn((m,-yt(m)))
    up=[(q,q==1 ? te/2 : yt(q)) for q in x];lo=[(q,-v) for (q,v) in reverse(up)];arc=[(.75+r*sind(t),r*cosd(t)) for t in range(d,0;length=24)]
    close=(1.6e-3,5.4e-4,1.8e-4,6e-5,2e-5)                                                               # points close to the corner, as the app's outline has them
    pts=vcat([turn(q) for q in up if q[1]>.751],arc,[q for q in up if q[1]<.749],[q for q in lo if 0<q[1]<p[1]-2e-3],[(p[1]-h,-yt(p[1]-h)) for h in close],[p],[turn((m+h,-yt(m+h))) for h in reverse(close)],[turn(q) for q in lo if q[1]>m+2e-3])
    open(path,"w") do io;println(io,"cornered");for (u,v) in pts;@printf(io,"%.15f %.15f\n",u,v);end;end
    path,p
end
bends(b)=((x,y)=wall(b);[(atand((x[i]-x[i-1])*(y[i+1]-y[i])-(y[i]-y[i-1])*(x[i+1]-x[i]),(x[i]-x[i-1])*(x[i+1]-x[i])+(y[i]-y[i-1])*(y[i+1]-y[i])),x[i],y[i]) for i in 2:length(x)-1])
@testset "A wall node on the control's corner" begin
    mktempdir() do dir
        thick=("PB_MESH"=>"256,96,3e-5,1.18,80,64","PB_MESH_LE_DS"=>"0","PB_MESH_TE_BASE"=>"6","PB_MESH_TE_DS"=>"5e-4","PB_MESH_TE_TOPOLOGY"=>"strip")
        for (te,more) in ((0.,()),(.004,thick)), d in (20.,35.)
            f,p=cornered(joinpath(dir,"c$(te)_$(d).dat"),d;te);b=mesh(f,more...,"PB_MESH_HINGE"=>"0.75,0.002,0.002,0.1");x,y=wall(b)
            @test minimum(hypot.(x.-p[1],y.-p[2]))<1e-9                                                   # exactly there
            t=[q for q in bends(b) if hypot(q[2]-p[1],q[3]-p[2])<.02 && abs(q[1])>1];@test length(t)==1 && abs(t[1][1]-d)<1 # so the whole turn is at one node, none cut off
            k=steps(b);q=max.(k[2:end]./k[1:end-1],k[1:end-1]./k[2:end]);x2=x[2:end-1];@test maximum(q[i] for i in eachindex(q) if .5<x2[i]<.95)<1.2   # and no jump of the cells about it
        end
        # a corner of the section's own nearer the hinge is not the control's: given its station, the mesh has its node on the right one, and with only the hinge's it does not
        f,p=cornered(joinpath(dir,"own.dat"),20.;kink=1.5e-3,at=.77);miss(knob)=(b=mesh(f,"PB_MESH_HINGE"=>knob);(x,y)=wall(b);minimum(hypot.(x.-p[1],y.-p[2])))
        X=[parse.(Float64,split(l)) for l in readlines(f)[2:end]];own=X[argmin([v[2]<0 ? abs(v[1]-p[1]-.012) : 9. for v in X])]
        @test p[1]<.75 && miss("0.75,0.002,0.002,0.1,0.75,$(p[1])")<1e-9 && miss("$(own[1]),0.002,0.002,0.1")>1e-5
        # a bend of the data at the trailing edge is not the control's corner: the cells there stay as they are without it
        f,p=cornered(joinpath(dir,"k.dat"),0.;kink=6e-4);b=mesh(f,"PB_MESH_HINGE"=>"0.92,0.002,0.002,0.1");g,_=cornered(joinpath(dir,"n.dat"),0.);a=mesh(g,"PB_MESH_HINGE"=>"0.92,0.002,0.002,0.1")
        @test any(q->q[2]>.98 && abs(q[1])>3,bends(b)) && maximum(abs.(wall(b)[1].-wall(a)[1]))<1e-3
        q,_=cornered(joinpath(dir,"q.dat"),20.;te=.004);why=try;mesh(q,thick[1:4]...,"PB_MESH_TE_TOPOLOGY"=>"aplus","PB_MESH_HINGE"=>"0.75,0.002,0.002,0.1");"";catch e;sprint(showerror,e);end
        @test occursin("a control's hinge needs te_topology=:strip",why)                                 # the other construction of a thick edge has no place for it
    end
end
@testset "What the setting refuses" begin
    for bad in ("0.75,0.001","0.75,0,0.001,0.1","12,0.001,0.001,0.1","0.75,0.001,0.001,0.9","a,b,c,d","0.75,0.001,0.001,0.1,0.75","0.75,0.001,0.001,0.1,0.75,NaN");@test_throws ArgumentError PBCav.read_knobs(Dict("PB_MESH_HINGE"=>bad));end
    mktempdir() do dir;f=flapped(joinpath(dir,"d0.dat"),0.);@test_throws ArgumentError mesh(f,"PB_MESH_HINGE"=>"0.75,0.00001,0.00001,0.01");end                          # more cells asked for than there are
end
