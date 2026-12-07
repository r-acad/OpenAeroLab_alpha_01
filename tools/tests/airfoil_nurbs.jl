# The NURBS section designer of Airfoil Lab: curve mathematics, fit, trailing-edge switch, outline, CAD export and routes.
#   julia --startup-file=no --project=. tools/tests/airfoil_nurbs.jl
using Test
const REPOSITORY=normpath(joinpath(@__DIR__,"..",".."))
const SCRATCH=normpath(joinpath(get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(REPOSITORY,"..","02_PRIVATE_PROJECT_DEVELOPMENT")),"TEMP_DELETEABLE","airfoil_nurbs_tests"))
mkpath(SCRATCH)
ENV["LUDWIG_PRIVATE_ROOT"]=mktempdir(SCRATCH)
include(joinpath(REPOSITORY,"apps","airfoil_web","src","server.jl"))
const A=AirfoilWeb
const N=A.AirfoilNurbs
const X=A.AirfoilNurbsExport

"NACA four-digit outline in the XFOIL order (upper trailing edge, nose, lower trailing edge), n intervals per surface."
function naca4(m,pc,t;n=80,closed=true)
    a4=closed ? -0.1036 : -0.1015
    yt(x)=5t*(0.2969sqrt(x)-0.1260x-0.3516x^2+0.2843x^3+a4*x^4)
    yc(x)=m==0 ? 0.0 : x<pc ? m/pc^2*(2pc*x-x^2) : m/(1-pc)^2*(1-2pc+2pc*x-x^2)
    dyc(x)=m==0 ? 0.0 : x<pc ? 2m/pc^2*(pc-x) : 2m/(1-pc)^2*(pc-x)
    xs=[(1-cos(pi*k/n))/2 for k in 0:n]
    up=[(x-yt(x)*sin(atan(dyc(x))),yc(x)+yt(x)*cos(atan(dyc(x)))) for x in xs]
    lo=[(x+yt(x)*sin(atan(dyc(x))),yc(x)-yt(x)*cos(atan(dyc(x)))) for x in xs]
    pts=vcat(reverse(up),lo[2:end]);first.(pts),last.(pts)
end
post(path,data)=A.app_handler(A.HTTP.Request("POST",path,["Content-Type"=>"application/json"],Vector{UInt8}(A.JSON3.write(data))))
body(response)=A.JSON3.read(String(copy(response.body)),Dict{String,Any})

@testset "Curve mathematics" begin
    # a quartic with one interior knot reproduces polynomials of degree 4, their derivatives and the partition of unity
    p=4;U=vcat(zeros(5),[0.4],ones(5));n=length(U)-p-1
    f(u)=1+2u-3u^2+0.5u^3+u^4;df(u)=2-6u+1.5u^2+4u^3;ddf(u)=-6+3u+12u^2
    ts=collect(range(0,1;length=40));B=N.basis_matrix(U,p,n,ts)
    @test maximum(abs,sum(Matrix(B);dims=2).-1)<1e-13
    c=Matrix(B)\f.(ts);S=N.NurbsCurve(p,U,hcat(c,2c))
    for u in (0.0,0.13,0.4,0.77,1.0)
        C=N.curve_ders(S,u,2)
        @test C[1,1]≈f(u) atol=1e-11
        @test C[2,1]≈df(u) atol=1e-9
        @test C[3,1]≈ddf(u) atol=1e-8
        @test C[1,2]≈2f(u) atol=1e-11
    end
    # the knot rule: symmetric about the nose, the middle control point's Greville abscissa on it
    for (p,nc) in ((4,15),(5,25),(4,14),(3,12))
        Uk=N.nose_knots(2.0,0.9,p,nc;ratio=3.0)
        @test length(Uk)==nc+p+1 && issorted(Uk) && Uk[1]==0 && Uk[end]==1
        mid=(nc+1)÷2;isodd(nc) && @test sum(Uk[mid+1:mid+p])/p≈0.45 atol=1e-3
    end
    @test N.default_ratio(4,15)==3.0
    @test 1.0<N.default_ratio(5,61)<N.default_ratio(5,25)<3.0
    # curvature: a circle of radius 0.25 traversed clockwise from its rearmost point is convex (positive) with curvature 4
    th=collect(range(0,-2pi;length=400));Sc,d=N.fit_ordered(0.25 .*cos.(th),0.25 .*sin.(th);degree=5,ncp=24,ratio=1.0)
    @test d<1e-6
    @test all(u->isapprox(N.kappa(Sc,u),4.0;rtol=2e-3),0.1:0.1:0.9)
end

@testset "Fit, trailing edge, outline" begin
    x,y=naca4(0.02,0.4,0.12)
    S,d=N.fit_outline(x,y;degree=4,ncp=15,name="naca 2412/test")
    @test S.name=="naca_2412_test" && S.p==4 && N.ncp(S)==15
    @test d<5e-4
    S2,d2=N.fit_outline(reverse(x),reverse(y);degree=4,ncp=15)          # the other orientation gives the same curve
    @test maximum(abs,S2.P.-S.P)<1e-10
    S25,d25=N.fit_outline(x,y;degree=5,ncp=25)
    @test d25<1e-4
    r=N.report(N.fit_outline(naca4(0.0,0.0,0.12)...;degree=5,ncp=31)[1])
    @test r["nose_radius"]≈1.1019*0.12^2 rtol=0.02                       # the NACA nose radius
    @test r["max_thickness"]≈0.12 atol=2e-4
    @test r["te_closed"] && r["monotone_surfaces"]
    # trailing edge: open to a thickness, close again
    @test N.te_gap(S)<1e-9
    So=N.set_trailing_edge(S,0.004)
    @test N.te_gap(So)≈0.004 atol=1e-12
    @test maximum(abs,So.P[8,:].-S.P[8,:])<1e-12                         # the leading-edge control point does not move
    yu(C,x0)=(c=N.curvature_samples(C;m=4001);i=argmin(abs.(c.x[2001:end].-x0))+2000;c.y[i])
    @test yu(So,0.5)-yu(S,0.5)≈0.001 atol=2e-5                          # a wedge: half the gap times x/c
    Sc=N.set_trailing_edge(So,0.0)
    @test N.te_gap(Sc)==0 && Sc.P[1,:]==Sc.P[end,:]
    @test maximum(abs,Sc.P.-S.P)<1e-10
    @test_throws ArgumentError N.set_trailing_edge(S,0.5)
    @test_throws ArgumentError N.fit_ordered(x[1:81],y[1:81];degree=4,ncp=15)     # one surface only: no nose inside the outline
    # unit chord and the solvers' outline
    Sn,scale=N.normalised(N.NurbsCurve(So.p,So.U,3 .*So.P.+[0.2 -0.1]))
    rn=N.report(Sn)
    @test scale≈1/3 rtol=1e-3
    @test abs(rn["leading_edge"]["x"])<1e-12 && abs(rn["leading_edge"]["y"])<1e-12 && abs(rn["chord"]-1)<1e-12
    xo,yo=N.outline(Sn;n=200)
    @test length(xo)==401 && argmin(xo)==201 && abs(xo[201])<1e-12
    @test (xo[1],yo[1])==(Sn.P[end,1],Sn.P[end,2]) && (xo[end],yo[end])==(Sn.P[1,1],Sn.P[1,2])
    @test A.AirfoilJXBackend._validate_dat_contour(xo,yo)===nothing
    # refit on other knots keeps the shape
    Sr,dr=N.refit(S25;degree=4,ncp=31)
    @test dr<2e-5 && Sr.p==4 && N.ncp(Sr)==31
end

@testset "Definition record" begin
    S,_=N.fit_outline(naca4(0.0,0.0,0.12)...;degree=4,ncp=15,name="n0012")
    D=N.definition_dict(S)
    @test D["schema"]==N.SCHEMA && D["order"]==5 && length(D["knots"])==20 && all(==(1.0),D["weights"])
    T=N.definition(A.JSON3.read(A.JSON3.write(D),Dict{String,Any}))       # through JSON
    @test T.p==S.p && T.U==S.U && T.P==S.P && T.name=="n0012"
    @test N.definition(merge(D,Dict("knots"=>10 .*D["knots"].+2))).U≈S.U  # any knot range is mapped to [0, 1]
    bad(change)=merge(D,change)
    @test_throws ArgumentError N.definition(bad(Dict("degree"=>1)))
    @test_throws ArgumentError N.definition(bad(Dict("knots"=>D["knots"][2:end])))
    @test_throws ArgumentError N.definition(bad(Dict("knots"=>reverse(D["knots"]))))
    @test_throws ArgumentError N.definition(bad(Dict("knots"=>vcat(zeros(4),D["knots"][5:end]./2 .+0.25))))
    @test_throws ArgumentError N.definition(bad(Dict("weights"=>vcat(2.0,ones(14)))))
    @test_throws ArgumentError N.definition(bad(Dict("control_points"=>[[0.0,NaN] for _ in 1:15])))
    @test_throws ArgumentError N.definition(bad(Dict("schema"=>"something else")))
end

@testset "CAD export" begin
    S,_=N.fit_outline(naca4(0.02,0.4,0.12)...;degree=4,ncp=15,name="n2412");So=N.set_trailing_edge(S,0.004)
    for (C,sharp) in ((S,true),(So,false)),span in (0.0,500.0)
        st=X.step_text(C;chord_mm=1000,span_mm=span,timestamp="2026-01-01T00:00:00")
        @test startswith(st,"ISO-10303-21;") && endswith(rstrip(st),"END-ISO-10303-21;")
        @test count("B_SPLINE_CURVE_WITH_KNOTS",st)==(span>0 ? 2 : 1)
        @test occursin("B_SPLINE_CURVE_WITH_KNOTS('n2412"*(span>0 ? " root" : "")*"',4,",st)
        @test occursin(sharp ? ",.UNSPECIFIED.,.T.,.F.," : ",.UNSPECIFIED.,.F.,.F.,",st)
        @test occursin("MANIFOLD_SOLID_BREP",st)==(span>0)
        @test count("ADVANCED_FACE",st)==(span>0 ? (sharp ? 3 : 4) : 0)
        @test count("POLYLINE",st)==(span==0 && !sharp ? 1 : 0)
        ids=[parse(Int,m.captures[1]) for m in eachmatch(r"(?m)^#(\d+)=",st)]
        @test ids==collect(1:length(ids))
        @test all(parse(Int,m.captures[1])<=length(ids) for m in eachmatch(r"#(\d+)",st))   # every reference is defined
        ig=X.iges_text(C;chord_mm=1000,span_mm=span,timestamp="20260101.000000")
        lines=split(rstrip(ig),'\n')
        @test all(l->ncodeunits(l)==80,lines)
        sections=[l[73] for l in lines]
        @test join(unique(sections))=="SGDPT" && issorted(sections;by=c->findfirst(==(c),"SGDPT"))
        nd=count(==('D'),sections);np=count(==('P'),sections)
        @test nd==2*((sharp ? 1 : 2)*(span>0 ? 2 : 1))
        @test lines[end][1:32]=="S"*lpad(count(==('S'),sections),7)*"G"*lpad(count(==('G'),sections),7)*"D"*lpad(nd,7)*"P"*lpad(np,7)
        dlines=[l for l in lines if l[73]=='D']
        @test parse(Int,dlines[1][1:8])==126 && parse(Int,dlines[1][9:16])==1
        @test sum(parse(Int,dlines[k][25:32]) for k in 2:2:nd)==np      # the parameter line counts add up
        @test startswith(first(l for l in lines if l[73]=='P'),"126,14,4,1,"*(sharp ? "1" : "0")*",1,0,")
    end
    @test_throws ArgumentError X.step_text(S;chord_mm=0)
    @test_throws ArgumentError X.iges_text(S;span_mm=-1)
end

@testset "Routes and the definition's passage to the solvers" begin
    r=post("/api/airfoil/nurbs/fit",Dict("airfoil"=>Dict("kind"=>"naca4","id"=>"2412"),"degree"=>4,"control_points"=>15))
    @test r.status==200
    fit=body(r);@test fit["ok"] && fit["fit_error"]<5e-4 && fit["ratio"]==3.0 && fit["report"]["control_points"]==15
    def=fit["nurbs"]
    x,y=naca4(0.0,0.0,0.12)
    r=post("/api/airfoil/nurbs/fit",Dict("coordinates"=>Dict("x"=>x,"y"=>y),"degree"=>5,"control_points"=>25,"name"=>"my section"))
    @test r.status==200 && body(r)["nurbs"]["name"]=="my_section" && body(r)["ratio"]<3
    r=post("/api/airfoil/nurbs/fit",Dict("nurbs"=>def,"degree"=>5,"control_points"=>21))
    @test r.status==200 && body(r)["nurbs"]["degree"]==5 && length(body(r)["nurbs"]["control_points"])==21
    @test post("/api/airfoil/nurbs/fit",Dict("nurbs"=>def,"degree"=>4,"control_points"=>3)).status==400
    r=post("/api/airfoil/nurbs/trailing-edge",Dict("nurbs"=>def,"thickness"=>0.003))
    # the thickness is in chords of the section, whatever the definition's own scale
    @test r.status==200 && abs(body(r)["report"]["te_thickness"]/body(r)["report"]["chord"]-0.003)<1e-7
    open_def=body(r)["nurbs"]
    r=post("/api/airfoil/nurbs/apply",Dict("nurbs"=>open_def,"name"=>"design A"))
    @test r.status==200
    applied=body(r);foil=applied["airfoil"]
    @test abs(applied["report"]["te_thickness"]-0.003)<1e-7 && abs(applied["report"]["chord"]-1)<1e-9
    @test foil["kind"]=="dat" && foil["id"]=="design_A.dat" && length(foil["coordinates"]["x"])==401 && foil["nurbs"]["name"]=="design_A"
    # the section runs as an embedded coordinate source and keeps its definition in the validated case and the saved request
    case=A._validated_case(Dict("airfoil"=>foil,"backends"=>["jxfoil"],"flow"=>Dict("reynolds"=>3e6,"alpha_deg"=>2.0,"mach"=>0.0)))
    @test case["airfoil"]["kind"]=="dat" && case["airfoil"]["nurbs"]["degree"]==4
    @test A._job_request(case)["airfoil"]["nurbs"]["control_points"]==foil["nurbs"]["control_points"]
    resolved=A.AirfoilJXBackend.resolve_airfoil(case["airfoil"])
    @test length(resolved.airfoil.x)==401
    # a definition that is not the coordinates' own is refused
    other=merge(foil,Dict("nurbs"=>merge(foil["nurbs"],Dict("control_points"=>[[q[1],1.01q[2]] for q in foil["nurbs"]["control_points"]]))))
    @test_throws ArgumentError A._validated_case(Dict("airfoil"=>other,"backends"=>["jxfoil"],"flow"=>Dict("reynolds"=>3e6,"alpha_deg"=>2.0,"mach"=>0.0)))
    # a plain coordinate file is unchanged by the new key
    plain=Dict("kind"=>"dat","id"=>"design_A.dat","coordinates"=>foil["coordinates"])
    @test !haskey(A._validated_case(Dict("airfoil"=>plain,"backends"=>["jxfoil"],"flow"=>Dict("reynolds"=>3e6,"alpha_deg"=>2.0,"mach"=>0.0)))["airfoil"],"nurbs")
    for (format,ext) in (("json",".nurbs.json"),("dat",".dat"),("step",".stp"),("iges",".igs"))
        r=post("/api/airfoil/nurbs/export",Dict("nurbs"=>open_def,"name"=>"design A","format"=>format,"chord_mm"=>250,"span_mm"=>format=="step" ? 100 : 0))
        @test r.status==200
        e=body(r);@test e["filename"]=="design_A"*ext && !isempty(e["text"])
        format=="json" && @test N.definition(A.JSON3.read(e["text"],Dict{String,Any})).P≈N.definition(foil["nurbs"]).P
        format=="dat" && @test length(split(strip(e["text"]),'\n'))==402
        format=="step" && @test occursin("MANIFOLD_SOLID_BREP",e["text"])
    end
    @test post("/api/airfoil/nurbs/export",Dict("nurbs"=>open_def,"format"=>"dxf")).status==400
    @test post("/api/airfoil/nurbs/apply",Dict("nurbs"=>merge(open_def,Dict("weights"=>fill(2.0,15))))).status==400
    @test post("/api/airfoil/nurbs/nothing",Dict()).status==404
    # a folded outline is refused before it reaches a solver
    P=[copy(q) for q in def["control_points"]];P[4],P[12]=P[12],P[4]
    r=post("/api/airfoil/nurbs/apply",Dict("nurbs"=>merge(def,Dict("control_points"=>P))))
    @test r.status==400 && occursin("not a valid section",body(r)["error"])
end
println("airfoil_nurbs: done")
