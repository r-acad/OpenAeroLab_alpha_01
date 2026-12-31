# Tests of the readers: Stage B's rule on synthetic numbers, parsing and Stage C on HL1's sealed runs with their published values.
include("read_lib.jl")
using Test
good=Dict("cl"=>1.,"cd"=>.01,"cm"=>0.,"flux_net"=>1e-14,"mass_step_err_max"=>1e-16)
s(rate,dtmed,n,fails;r=good)=(;rate,dtmed,n,fails,r)
const B=s(1.,.004,40,5)
@testset "stage B rule" begin
    @test stage_b(B,s(3.1,.021,40,1))[1]=="PASS"
    @test stage_b(B,s(2.9,.021,40,1))==("FAIL",["rate"])
    @test stage_b(B,s(4.,.019,40,1))==("FAIL",["step size"])
    @test stage_b(s(1.,.01,40,5),s(4.,.025,40,1))==("FAIL",["step size"])
    @test stage_b(B,s(4.,.03,24,1))==("FAIL",["accepted steps"])
    @test stage_b(B,s(4.,.03,40,3))==("FAIL",["linear failures"])
    @test stage_b(s(1.,.004,40,0),s(4.,.03,40,0))[1]=="PASS"
    @test stage_b(s(1.,.004,100,1),s(4.,.03,100,2))==("FAIL",["linear failures"])
    @test stage_b(s(0.,0.,0,10),s(0.,0.,0,10))[1]=="FAIL"
    @test stage_b(B,s(4.,.03,40,1;r=merge(good,Dict("cd"=>"NaN"))))==("FAIL",["finite loads or mass"])
    @test stage_b(B,s(4.,.03,40,1;r=merge(good,Dict("flux_net"=>1e-4))))==("FAIL",["finite loads or mass"])
end
@testset "parsing on HL1 (known values in cost.out)" begin
    d=march(hl1("dense"));l=march(hl1("lab"))
    @test d.n==1298 && d.fails==165 && isapprox(d.time,5.21003;atol=1e-5) && isapprox(d.wall,7200.895;atol=1e-3)
    @test l.n==2083 && l.fails==28 && isapprox(l.time,183.84;atol=1e-3)
    @test isapprox(hl1rate(),8.98e-4;rtol=2e-3)
    # A healthy march must be able to meet the step floor: HL1's Lab run from the refined checkpoint's time on, at every length a
    # 240 s march could have.
    h=table(hl1("lab","loads_history.csv"));dt=col(h,"dt");k=findfirst(>=(5.21),col(h,"t"))
    low=minimum(median(dt[k+10:k+n-1]) for n in 25:130);println("lowest median step of a healthy march ",low)
    @test low>.02
end
@testset "October's settling check" begin
    t=collect(1.:200.);one=ones(200)
    @test settled(t,one,.01one).ok
    @test !settled(t[1:150],one[1:150],.01one[1:150]).ok                         # fewer than N+1 steps
    @test settled(t[1:151],one[1:151],.01one[1:151]).ok
    x=copy(one);x[190]+=2e-4;@test !settled(t,x,.01one).ok                       # CL range 2e-4
    y=.01one;z=copy(y);z[190]*=1+4e-4;@test !settled(t,one,z).ok                 # CD range 4e-4 relative, 4e-6 absolute
    z=copy(y);z[190]*=1+2e-4;@test settled(t,one,z).ok
    w=copy(one);w[151:200].+=.9e-4;q=settled(t,w,y)                             # range inside, continued drift outside
    @test q.cl_range<=1e-4 && q.cl_drift>1e-4 && !q.ok
    @test settled(hl1("lab")).ok && !settled(hl1("dense")).ok
end
@testset "only the registered run is read" begin
    l=TOML.parsefile(hl1("lab","result.toml"));d=TOML.parsefile(hl1("dense","result.toml"));b=first(SETTINGS)
    @test isempty(differences(l,l,b,7200.)) && isempty(differences(d,d,b,7200.))
    @test differences(d,d,b,240.)==["wall_cap"]
    @test sort(differences(d,d,(.99,60,1,1),7200.))==["PB_CPL_AU","PB_CPL_RESTART"]
    @test "PB_CPL_SWEEPS" in differences(d,d,(.8,30,2,1),7200.)
    @test all(in(differences(d,l,b,7200.)),("mesh","mesh_cells","PB_MESH","PB_MESH_REMAP_LAW"))
    e=copy(d);e["knob_receipt"]=replace(d["knob_receipt"],"PB_CPL_ETA=0.1(default)"=>"PB_CPL_ETA=0.3")
    @test differences(e,d,b,7200.)==["PB_CPL_ETA"]
    e["knob_receipt"]=replace(d["knob_receipt"],"PB_CPL_AU=0.8"=>"PB_CPL_AU=0.99","PB_CPL_SWEEPS=1(default)"=>"PB_CPL_SWEEPS=1")
    @test isempty(differences(e,d,(.99,30,1,1),7200.))
    @test "alpha_deg" in differences(merge(d,Dict("alpha_deg"=>12.)),d,b,7200.)
end
include(hl1("files.jl"))
include(hl1("metric.jl"))
include(joinpath(LABSRC,"server.jl"))
include(hl1("admit.jl"))
include("read_c.jl")
@testset "stage C reader on HL1's runs" begin
    @test read_c("lab",hl1("lab"),hl1("lab.out"))=="PASS"
    @test read_c("dense",hl1("dense"),hl1("dense.out"))=="EXCLUDED"
    t=TOML.parsefile(hl1("lab","result.toml"));a=scored(t)
    for (g,p,m) in ((80,14.17,12.81),(120,16.86,16.61),(180,20.29,18.74))
        @test isapprox(a.scores[g].pct,p;atol=.006) && isapprox(a.scores[g].matched,m;atol=.006)
    end
    @test !difference(a,a,80).flag && length(compare(a,a))==9
    @test difference(a,scored(merge(t,Dict("cd"=>.97t["cd"]))),80).flag                      # 3 percent
    low=scored(merge(t,Dict("cd"=>.0175)));high=scored(merge(t,Dict("cd"=>.0178)))                  # 1.7 percent, across the 10 percent limit
    @test (low.scores[80].decision,high.scores[80].decision)==("screen","review") && difference(low,high,80).flag
    @test !difference(low,scored(merge(t,Dict("cd"=>.0174))),80).flag
end
@testset "a run that blew up is a FAIL, not a crash" begin
    mktempdir() do dir
        for f in ("surface_cp.csv","loads_history.csv","rejection_history.csv");cp(hl1("lab",f),joinpath(dir,f));end
        t=TOML.parsefile(hl1("lab","result.toml"));merge!(t,Dict("cl"=>"NaN","cd"=>"NaN","outcome"=>"DIVERGED","exit_code"=>1))
        open(io->TOML.print(io,t),joinpath(dir,"result.toml"),"w")
        @test read_c("lab",dir,hl1("lab.out"))=="FAIL"
    end
end
