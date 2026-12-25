# Reproducible checks for point decisions without external measurements or a flow solve.
using Test
const ROOT=normpath(@__DIR__,"../..")
const PRIVATE=get(ENV,"LUDWIG_PRIVATE_ROOT",joinpath(dirname(ROOT),"02_PRIVATE_PROJECT_DEVELOPMENT"))
const SCRATCH=mktempdir(mkpath(joinpath(PRIVATE,"TEMP_DELETEABLE","section_evidence_tests")))
ENV["LUDWIG_PRIVATE_ROOT"]=SCRATCH
include(joinpath(ROOT,"apps","airfoil_web","src","server.jl"))
const A=AirfoilWeb
const Q=A.SectionAssessment
const P=A.PressureMetrics
const B=A.CFDBackend

@testset "Supported pressure taps, sign, peak and shock" begin
    u=[(.10,-2.),(.01,-1.),(.21,-1.)]
    p=P.compare(Dict("upper"=>u),Dict("upper"=>[(0.,1.),(.01,-.9),(.055,-1.5),(.1,-2.),(.15,-1.)]))
    @test (p.all.count,p.all.total,p.nose.count)==(3,5,3)
    @test p.peak.error==0 && p.peak.x==.1
    @test p.all.bias≈-.1/3 && p.all.mae≈.1/3
    @test length(P.warnings(p))==1
    @test_throws ArgumentError P.sorted_curve([(.1,2.),(.1,3.)])
    @test_throws ArgumentError P.sorted_curve([(.1,NaN)])
    m=.729
    c=P.crossing([(0.,0.),(1.,0.)],m).cpstar
    @test c<0
    @test P.crossing([(.5,c-1),(.6,c+1)],m).x≈.55
    @test P.crossing([(.5,c-1),(.55,c),(.6,c+1)],m).status=="resolved"
    @test P.crossing([(.5,c-1),(.55,c),(.6,c)],m).status=="ambiguous"
    @test P.crossing([(.5,c-1),(.55,c+1),(.6,c-1),(.65,c+1)],m).status=="ambiguous"
    @test P.crossing([(.4,c-1),(.6,c+1)],m).status=="gap"
    @test P.crossing([(.1,c-1),(.15,c+1)],m).status=="absent"
    @test P.crossing([(.5,c-1),(.6,c+1)],1.).status=="outside"
    @test isnothing(A.SectionDesign.catalog().evidence)
    write(joinpath(SCRATCH,"evidence.json"),"{}")
    @test isnothing(@test_logs (:warn,r"Local solver") A.SectionDesign.load_evidence(SCRATCH))
end

function point(b)
    cp=Dict("upper"=>[(x,-1+x) for x in 0:.025:1],"lower"=>[(x,1-x) for x in 0:.025:1])
    d=Dict{String,Any}("mach"=>0.,"reynolds"=>6e6)
    Dict{String,Any}("backend"=>b,"alpha_deg"=>0.,"cl"=>1.,"cd"=>.01,"cm"=>-.1,"cp"=>cp,
        "diagnostics"=>d,"status"=>"completed","converged"=>true,
        "provenance"=>Dict{String,Any}("status"=>"ok","converged"=>true))
end
function assess!(p,kind="naca4";pack=nothing,flow=Dict())
    A.SectionFidelity.annotate!(p)
    Q.annotate!(p,Dict("flow"=>flow,"airfoil"=>Dict("kind"=>kind,"id"=>"0012"));pack)
    p["operating_check"]
end
@testset "Native and experimental evidence remain separate" begin
    for b in ("jxfoil","xfoil","lowspeed","transonic","cavitation")
        p=point(b)
        p["status"]="not_converged"
        q=assess!(p)
        @test q["decision"]=="review" && isnothing(q["reference"])
        @test p["status"]=="not_converged"
    end
    for b in ("jxfoil","xfoil")
        p=point(b)
        @test assess!(p,"dat")["decision"]=="screen"
        @test isnothing(assess!(p;flow=Dict("gurney_height"=>.01))["reference"])
        @test !isnothing(assess!(p)["reference"])
        p["provenance"]["status"]="plateau"
        @test assess!(p)["decision"]=="review"
    end
    p=point("lowspeed")
    d=p["diagnostics"]
    merge!(d,Dict("solver_outcome"=>"STEADY","mesh_gate_failures"=>String[],"foil_sha256"=>"x",
        "steady_residual"=>1.e-6,"steady_tol"=>1.e-6,"steady_k"=>1.e-7,"steady_w"=>1.e-7,"turb_steady_tol"=>1.e-7))
    @test assess!(p;pack=(geometry="y",))["decision"]=="screen"
    @test assess!(p;pack=(geometry="x",))["lift_delta"]>.9
    d["laminar_nose"]=Dict("upper"=>.2,"lower"=>.4)                     # the tunnel's grit strips are no reference for a laminar layer
    @test isnothing(assess!(p;pack=(geometry="x",))["reference"]) && p["operating_check"]["decision"]=="screen"
    delete!(d,"laminar_nose")
    p["alpha_deg"]=10.
    p["cl"]=(1-.01sind(10))/cosd(10)
    d["reynolds"]=2.88e6
    rows=[(;x,measured=x-1) for x in 0:.05:1]
    pack=(geometry="x",fresh=(pressure=(;rows),))
    @test assess!(p;pack)["decision"]=="compared"
    @test assess!(p;pack)["pressure"].all.count==21
    @test assess!(p,"dat";pack=merge(pack,(geometry="y",imported="x")))["decision"]=="compared"
    d["steady_k"]=2.e-7
    @test assess!(p;pack)["decision"]=="review"
    @test !p["operating_check"]["numerical"]
    d["steady_k"]=1.e-7
    push!(d["mesh_gate_failures"],"skew")
    @test isnothing(assess!(p;pack)["reference"])
    p=point("transonic")
    d=p["diagnostics"]
    merge!(d,Dict("mach"=>.729,"trip_upper"=>.03,"trip_lower"=>.03,"reynolds"=>6.5e6,
        "physical_sanity"=>true,"convergence_guard"=>Dict("status"=>"early_stop_eligible"),
        "newton"=>Dict{String,Any}("final_mass_imbalance"=>1.e-8,"final_six_over_cold"=>fill(1e-6,6))))
    p["alpha_deg"]=2.31
    @test isnothing(assess!(p,"dat")["reference"])
    @test assess!(p,"rae2822")["pressure"].all.total==103
    d["trip_lower"]=.05
    @test isnothing(assess!(p,"rae2822")["reference"])
    d["newton"]["final_mass_imbalance"]=.02
    @test assess!(p,"rae2822")["decision"]=="review"
end
@testset "Cavity inventory and unequal physical intervals" begin
    function block(a)
        # Exact two-phase volume at twice saturation pressure with nonzero liquid compliance.
        U=zeros(2,3,4)
        U[:,:,4].=a/50
        U[:,:,1].=(1-a)/(.99999-.01/2)+a/50
        p=fill(NaN,4,5)
        p[2:3,2:4].=2.
        (;solver=(g=1,NI=2,NJ=3,vol=fill(2f0,2,3)),conserved=(;U),pressure=p,
            tem=(eos=1,wallis=1,vaploc=1,ncg=0,lq=.01,p_v=1.,a2l=1.e5,rho_l_sat=1.,rho_v_sat=.01,psm=0.))
    end
    @test B.SpeciesVolume.inventory(merge(block(.25),(strip=nothing,))).volume≈3
    @test B.SpeciesVolume.inventory(merge(block(.25),(strip=block(.5),))).volume≈9
    @test B.SpeciesVolume.block(block(.25)).peak≈.25
    times=sort!(vcat(collect(0.:.2:100.),collect(.03:.2:48.)))
    h=[Dict("t_ctu"=>t,"cl"=>.5,"cd"=>.02,"cm"=>-.1,"vapor_volume"=>t/100.,"phase_volume_closure"=>0.) for t in times]
    stats()=B._species_time_statistics(h;time_step_refined=true)
    t=stats()
    @test t["cavity"]["quarter_means"]≈[.5625,.6875,.8125,.9375]
    @test t["cavity"]["relative_spread"]≈.5
    @test t["cavity"]["status"]=="changing" && t["physical_mean_eligible"]
    p=point("cavitation")
    merge!(p["diagnostics"],Dict("fluid"=>"water","clock"=>"physical time","time_statistics"=>t))
    @test assess!(p)["decision"]=="review" && p["pressure_check"]["status"]=="snapshot"
    for r in h
        r["vapor_volume"]=.5
    end
    p["diagnostics"]["time_statistics"]=stats()
    @test assess!(p)["decision"]=="screen"
    @test stats()["cavity"]["status"]=="within_band"
    d=p["diagnostics"]
    d["mesh_blocks"]=2
    @test assess!(p)["decision"]=="review"
    d["interface_flux_single_valued"]=true
    d["pair_conservation"]=Dict("mass_residual_relative"=>1e-12,"species_residual"=>1.e-14,
        "species_inventory"=>.01,"species_change"=>.001)
    @test assess!(p)["decision"]=="screen"
    d["pair_conservation"]["species_residual"]=.0001
    @test !assess!(p)["numerical"]
    for r in h
        r["vapor_volume"]=0.
    end
    @test stats()["cavity"]["status"]=="no_vapor"
    h[2]["phase_volume_closure"]=.001
    @test stats()["cavity"]["status"]=="conservation"
    delete!(h[2],"vapor_volume")
    @test stats()["cavity"]["status"]=="invalid_inventory"
    for r in h
        delete!(r,"vapor_volume")
    end
    @test !haskey(stats(),"cavity")
end

@testset "Tunnel frames, volume inventory and wall taps" begin
    times=Dict("t_ctu"=>collect(.1:.1:12.),"Cl"=>collect(.01:.01:1.2),"Cd"=>fill(.02,120))
    inv=[Dict("t_ctu"=>string(t),"mass"=>"4","mass_error"=>"0","phase_volume_closure"=>"0","vapor_volume_total"=>".03") for t in times["t_ctu"]]
    wall=[Dict("t_ctu"=>string(t),"cp_x0.10"=>string(-t)) for t in times["t_ctu"]]
    w()=B._tunnel_window(times,inv,12.,120;wall)
    @test w()["status"]=="within_band" && w()["frames"]==40
    @test only(w()["upper_mean"])≈[.1,-10.05]
    @test w()["cl_mean"]≈1.005 && w()["cd_mean"]≈.02
    @test B._tunnel_window(times,inv,12.,30)["status"]=="insufficient"
    inv[120]["vapor_volume_total"]="1"
    @test w()["status"]=="changing"
    inv[120]["mass_error"]=".1"
    @test w()["status"]=="conservation"
    wall[100]["t_ctu"]="0"
    @test !haskey(w(),"upper_mean")
    inv[30]["t_ctu"]="0"
    @test w()["status"]=="insufficient"
    p=point("cavitation")
    p["diagnostics"]["tunnel_window"]=w()
    @test assess!(p)["decision"]=="review"
end
