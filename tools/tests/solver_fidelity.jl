# No flow solve or executable is needed here.
using Test
const ROOT=normpath(@__DIR__,"../..")
const PRIVATE=get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(dirname(ROOT),"02_PRIVATE_PROJECT_DEVELOPMENT"))
const SCRATCH=mktempdir(mkpath(joinpath(PRIVATE,"TEMP_DELETEABLE","section_fidelity_tests")))
ENV["LUDWIG_PRIVATE_ROOT"]=SCRATCH
include(joinpath(ROOT,"apps","airfoil_web","src","server.jl"))
const A=AirfoilWeb
const F=A.SectionFidelity
const B=A.CFDBackend
const X=A.AirfoilXfoilBackend
function example(b)
    xs=collect(0:.025:1)
    cp=Dict("upper"=>[Dict("x"=>x,"cp"=>-1+x) for x in reverse(xs)],
        "lower"=>[[x,1-x] for x in xs])
    Dict{String,Any}("backend"=>b,"alpha_deg"=>0.,"cl"=>1.,"cd"=>.01,"cm"=>-.1,"cp"=>cp,"status"=>"completed")
end
@testset "Pressure evidence on each 2D route" begin
    for b in ("lowspeed","transonic","cavitation","jxfoil","xfoil")
        p=example(b)
        F.annotate!(p)
        r=p["pressure_check"]
        @test r["status"]=="consistent" && r["minimum"]==-1
        @test r["normal_pressure"]≈1.
        @test p["status"]=="completed"
        p["alpha_deg"]=30.;p["cl"]=(1-.01sind(30))/cosd(30)
        @test abs(F.check_pressure(p)["difference"])<1e-12
        p["cl"]=-1.
        @test F.check_pressure(p)["status"]=="review"
        p["diagnostics"]=Dict("time_mode"=>"physical")
        @test F.check_pressure(p)["status"]=="snapshot"
        @test !haskey(F.check_pressure(p),"difference")
        p["cp"]["lower"][4][2]=NaN
        @test !haskey(F.check_pressure(p),"minimum")
        @test F.check_pressure(example(b))["side"]=="upper"
    end
    for f in (v->deleteat!(v,3:20),v->pop!(v),v->empty!(v),v->push!(v,v[1]))
        p=example("jxfoil");f(p["cp"]["lower"])
        @test F.check_pressure(p)["status"]=="incomplete"
    end
    @test F.area([(0.,1.),(.5,.5),(1.,0.)],.1,.9)≈.4
    @test F.check_pressure(Dict())["status"]=="incomplete"
    @test !haskey(F.annotate!(example("lbm")),"pressure_check")
end
@testset "XFOIL pressure file integrity" begin
    path=joinpath(SCRATCH,"cp.txt")
    lines=[string(x," ",1-x) for x in vcat(collect(range(1,0;length=121)),collect(range(1/119,1;length=119)))]
    function bothfaces(data)
        write(path,"# x Cp\n"*join(data,"\n"))
        cp=X._cp(path)
        !isempty(cp["upper"])&&!isempty(cp["lower"])
    end
    @test bothfaces(lines)
    @test !bothfaces(lines[1:end-1])
    @test !bothfaces(vcat(lines,lines[end]))
    for bad in ("0.1 NaN","0.1","0.2 **","0.2 0.3 0.4","")
        v=copy(lines);v[5]=bad
        @test !bothfaces(v)
    end
    @test !bothfaces(reverse(sort(lines)))
    twin=vcat([string(x," 0.1") for x in range(1,1e-5;length=120)],
              [string(x," 0.2") for x in range(1e-5,1;length=120)])
    @test bothfaces(twin)
    cp=X._cp(path)
    @test length(cp["upper"])==length(cp["lower"])==120
    @test cp["upper"][1]["cp"]==.1 && cp["lower"][1]["cp"]==.2
    @test F.check_pressure(Dict("cp"=>cp,"alpha_deg"=>0.,"cl"=>.1,"cd"=>.01))["status"]=="consistent"
    for i in (119,122,16)
        wrong=copy(twin);wrong[i]=wrong[120]
        @test !bothfaces(wrong)
    end
    wrong=copy(twin);wrong[120]=wrong[119];wrong[130]=wrong[121]
    @test !bothfaces(wrong)
    wrong=copy(twin);wrong[70]=wrong[69]
    @test !bothfaces(wrong)
end
@testset "Projected panels cannot supply missing viscous station data" begin
    x=collect(0:.025:1)
    bl=Dict(side=>Dict("x"=>copy(x),"ue"=>ones(length(x))) for side in ("upper","lower"))
    p=example("jxfoil");p["boundary_layer"]=bl
    @test F.annotate!(p)["station_coverage"]=="covered"
    bl["lower"]["x"][1]=.021
    @test F.annotate!(p)["station_coverage"]=="incomplete"
    @test p["pressure_check"]["status"]=="consistent"
    bl["lower"]["x"][1]=0.
    bl["upper"]["ue"][4]=NaN
    @test F.station_coverage(bl)=="incomplete"
    pop!(bl["lower"]["x"])
    @test F.station_coverage(Dict("upper"=>bl["lower"],"lower"=>bl["lower"]))=="incomplete"
    @test F.station_coverage(nothing)=="incomplete"
end
@testset "Explicit two-face trips and failed angles" begin
    f=Dict{String,Any}("trip_upper"=>.02,"trip_lower"=>.1,"reynolds"=>6e6,"ncrit"=>9.)
    @test F.trips(f)==(.02,.1)
    for x in (0,-.01,1.1,nothing,NaN,true)
        @test_throws ArgumentError F.trips(merge(f,Dict("trip_lower"=>x)))
    end
    @test_throws ArgumentError F.trips(Dict("trip_upper"=>.1))
    seen=[]
    function stub(foil,a;kwargs...)
        push!(seen,(a,kwargs[:xtr_top],kwargs[:xtr_bot]))
        error("forced failure")
    end
    points=F.tripped_sweep(nothing,[2.,1.],f;solve=stub)["points"]
    @test seen==[(1.,.02,.1),(2.,.02,.1)]
    @test all(p->p["status"]=="error" && !p["converged"],points)
    @test only(F.tripped_sweep(nothing,[1.],f;mach=.2,solve=stub)["points"])["status"]=="unsupported"
    p=example("jxfoil");p["provenance"]=f;p["top_xtr"]=.03;p["bot_xtr"]=.05
    @test F.annotate!(p)["transition_check"]=="review"
    p["top_xtr"]=.01
    @test F.annotate!(p)["transition_check"]=="within"
    req=Dict{String,Any}("airfoil"=>Dict("kind"=>"naca4","id"=>"0012"),"backends"=>["jxfoil"],
        "flow"=>merge(f,Dict("mach"=>0.,"alpha_deg"=>1.,"jxfoil_prescribed"=>true)))
    @test A._validated_case(req)["flow"]["jxfoil_prescribed"]===true
    req["flow"]["trip_lower"]=0.
    @test_throws ArgumentError A._validated_case(req)
    delete!(req["flow"],"jxfoil_prescribed")
    @test !haskey(A._validated_case(req)["flow"],"jxfoil_prescribed")
end
@testset "Only the last qualified steady point may seed guarded continuation" begin
    d=mktempdir(SCRATCH)
    for b in ("lowspeed","transonic")
        p=example(b)
        g=b=="lowspeed" ? "solver_steady_stop" : "early_stop_eligible"
        p["diagnostics"]=Dict{String,Any}("time_mode"=>"steady","steady_assessment"=>Dict("converged"=>true),
            "convergence_guard"=>Dict("status"=>g),"physical_sanity"=>true)
        prev="initial"
        @test B._next_warm_start(b,p,SCRATCH,prev,true)===nothing
        @test B._next_warm_start(b,p,SCRATCH,prev,false)==prev
        write(joinpath(d,"state_checkpoint.jls"),"state")
        prev=B._next_warm_start(b,p,d,prev,true)
        @test prev==d
        p["status"]="not_converged"
        prev=B._next_warm_start(b,p,d,prev,true)
        @test prev===nothing
        @test B._next_warm_start(b,nothing,d,"previous",true)===nothing
        @test B._next_warm_start(b,p,d,nothing,false)==d
        p["status"]="completed"
        p["diagnostics"]["time_mode"]="physical"
        @test B._next_warm_start(b,p,d,prev,true)===nothing
        p["diagnostics"]["time_mode"]="steady"
        p["diagnostics"]["convergence_guard"]["status"]="stalled_stop"
        @test B._next_warm_start(b,p,d,prev,true)===nothing
        p["diagnostics"]["convergence_guard"]["status"]=g
        p["cd"]=NaN
        @test B._next_warm_start(b,p,d,prev,true)===nothing
    end
end
