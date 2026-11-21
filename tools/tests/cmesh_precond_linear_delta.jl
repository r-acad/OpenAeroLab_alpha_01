# Test of the opt-in linear-wave floor of the Roe-block preconditioner (environment LUDWIG_PRECOND_LINEAR_DELTA,
# src/compressible/cmesh_steady_newton_linear_ka.jl; 19 Nov 2026). Fresh processes, since the switch is read at load:
#   1. parsing: unset or empty gives the sentinel -1 (the old floor); 0 and 0.05 are read; non-numbers and values
#      outside [0, 1] are refused;
#   2. the dissipation matrix |A| of `_newton_roe_abs` on a face along the flow (un = 0): unset, eigenvalues
#      (0.3c, 0.3c, c, c); with 0, (0, 0, c, c); with 0.05, (0.05c, 0.05c, c, c); on a face with un = 0.5c the
#      acoustic eigenvalues stay |un -+ c| in every setting; and the unset matrix equals, entry for entry, the matrix
#      evaluated with the switch set to the acoustic delta (0.3), on random states;
#   3. 30 steps of the small-airfoil Newton march with Roe's flux and the switch at 0: finite and physical.
#   julia --startup-file=no --project=src tools/tests/cmesh_precond_linear_delta.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_AUSM_MINF", "LUDWIG_ROE_ENTROPY_FLOOR", "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS",
              "LUDWIG_PRECOND_LINEAR_DELTA")
function run_julia(code; env...)
    e = Dict{String,String}(k => v for (k, v) in ENV if !(k in VARS))
    for (k, v) in env; e[String(k)] = v; end
    cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, e)
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    (ok, String(take!(out)), String(take!(err)))
end
const LOAD = """
using KernelAbstractions, StaticArrays, LinearAlgebra, TOML, SHA, Dates, Serialization, Random
const LBM_F = Float32
include(raw"$(joinpath(ROOT, "src", "collision", "lattice.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_gen.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_metrics.jl"))")
include(raw"$(joinpath(ROOT, "src", "compressible", "cmesh_solver_ka.jl"))")
const M = CMeshSolverKA
"""
# eigenvalues of |A| over c at un = 0 and at un = 0.5c, and a hash of |A| on 200 random states (delta 0.3)
const EIG = LOAD * """
g1=0.4;cons(r,u,v,p)=SVector(r,r*u,r*v,p/g1+r*(u*u+v*v)/2)
c=sqrt(1.4*1.0/1.0);nx,ny=0.6,0.8
q0=cons(1.0,-0.8*c,0.6*c,1.0)          # velocity along the face: un = 0
q5=cons(1.0,0.5c*nx-0.3c*ny,0.5c*ny+0.3c*nx,1.0)
e0=sort(real(eigvals(Matrix(M._newton_roe_abs(q0,q0,nx,ny,g1,0.3)))))./c
e5=sort(real(eigvals(Matrix(M._newton_roe_abs(q5,q5,nx,ny,g1,0.3)))))./c
rng=MersenneTwister(7);acc=Float64[]
for _ in 1:200
    ql=cons(0.5+rand(rng),randn(rng),randn(rng),0.5+rand(rng));qr=cons(0.5+rand(rng),randn(rng),randn(rng),0.5+rand(rng))
    th=2pi*rand(rng);append!(acc,vec(Matrix(M._newton_roe_abs(ql,qr,cos(th),sin(th),g1,0.3))))
end
print(M.PRECOND_LINEAR_DELTA,' ',join(round.(e0;digits=10),','),' ',join(round.(e5;digits=10),','),' ',bytes2hex(sha256(reinterpret(UInt8,acc))))
"""

@testset "parsing and the Roe-block eigenvalues" begin
    r = Dict(k => run_julia(EIG; (k === :unset ? () : (:LUDWIG_PRECOND_LINEAR_DELTA => k,))...) for k in (:unset, "0", "0.05", "0.3"))
    for (k, v) in r; println(k, " => ", v[2]); @test v[1]; end
    p(k) = split(r[k][2])
    @test p(:unset)[1] == "-1.0" && p("0")[1] == "0.0" && p("0.05")[1] == "0.05"
    ev(s) = parse.(Float64, split(s, ','))
    @test isapprox(ev(p(:unset)[2]), [0.3, 0.3, 1, 1]; atol=1e-9)
    @test isapprox(ev(p("0")[2]), [0, 0, 1, 1]; atol=1e-9)
    @test isapprox(ev(p("0.05")[2]), [0.05, 0.05, 1, 1]; atol=1e-9)
    for k in (:unset, "0", "0.05")                       # acoustic eigenvalues unchanged at un = 0.5c: 0.5 and 1.5
        e = ev(p(k)[3]); @test isapprox(e[end-1:end], [0.5, 1.5]; atol=1e-9)
    end
    @test p(:unset)[4] == p("0.3")[4]                    # unset = the switch at the acoustic delta, entry for entry
    @test p(:unset)[4] != p("0")[4]
    for bad in ("x", "-0.1", "1.5")
        ok, _, err = run_julia(LOAD * "print(M.PRECOND_LINEAR_DELTA)"; LUDWIG_PRECOND_LINEAR_DELTA=bad)
        @test !ok && occursin("LUDWIG_PRECOND_LINEAR_DELTA must be a number in [0, 1]", err)
    end
end

const MARCH = LOAD * """
function small_nodes()
    xs=[.5*(1-cospi(k/24)) for k in 0:24]
    yt(x)=x==1.0 ? 0.0 : 5*.12*(.2969*sqrt(x)-.126x-.3516x^2+.2843x^3-.1036x^4)
    foil=CMeshGen.AirfoilPts(vcat(reverse(xs),xs[2:end]),vcat(-reverse(yt.(xs)),yt.(xs[2:end])))
    mesh=CMeshGen.generate_cmesh(foil;n_foil=48,n_wake=12,n_normal=20,dn1=.003,growth_max=1.8,R_ff=20.,L_wake=20.,smooth_iters=60,bl_freeze=5)
    (X=mesh.X,Y=mesh.Y,NIW=mesh.NIW,NIF=mesh.NIF,NI=mesh.NI,NJ=mesh.NJ)
end
nd=small_nodes();T=Float64
met=CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=-10.,trip_lower=-10.,scalar_type=T)
cx,cy,cz,w,_,_=build_d3q39_static(T)
s=M.build_sol_ka(KernelAbstractions.CPU(),met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=w,scalar_type=T)
s.wall_flux=true;s.fullvisc=Int32(1)
M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=:venkat,smooth_coefficient=.05f0);M.newton_unlimited_reconstruction!(s)
M.set_freestream_ka!(s,.3,4.);s.nu_lam=hypot(s.uxi,s.uyi)/1e5
M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0);M.sst_step_ka!(s;corrected_wall_metric=true)
m=M.newton_rans_init(s;cfl=5.,agg=(4,4))
M.newton_rans_march!(s,m;nsteps=30,cflmax=1e3,growth=1.5,every=10,quiet=true,rre=(3,8),blocks=:roe,delta=.3,lintol=.3,maxit=60,load_tol=1e-9,window=10)
cl,cd=M.loads_ka(s)
print(M._airfoil_physical_state(s.rho,s.ux,s.uy,s.T),' ',isfinite(cl)&&isfinite(cd),' ',cl,' ',cd)
"""
@testset "small-airfoil march, Roe's flux, linear-wave floor 0" begin
    ok, out, err = run_julia(MARCH; LUDWIG_KINETIC_FLUX="roe", LUDWIG_PRECOND_LINEAR_DELTA="0")
    println(out); ok || println(err)
    r = split(out)
    @test ok && r[1] == "true" && r[2] == "true"
end
