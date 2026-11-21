# Test of the opt-in SST stress-limiter constant (environment LUDWIG_SST_A1, src/cmesh/cmesh_flux_core.jl; 19 Nov 2026):
#   1. parsing at load: unset or empty gives Menter's 0.31 (Float64 0.31 and Float32 0.31f0, the literals it replaces);
#      a valid value is read; a non-number or a value outside (0, 1) is refused;
#   2. fresh processes, 30 Newton steps of the small-airfoil march (SST, default form): LUDWIG_SST_A1=0.31 is the
#      default bit for bit (state hash), 0.28 changes the state, keeps k and omega positive and lowers the eddy
#      viscosity where the limiter acts (the largest eddy viscosity falls).
#   julia --startup-file=no --project=src tools/tests/cmesh_sst_a1.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const LATTICE = joinpath(ROOT, "src", "collision", "lattice.jl")
const CORE = joinpath(ROOT, "src", "cmesh", "cmesh_flux_core.jl")
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_AUSM_MINF", "LUDWIG_ROE_ENTROPY_FLOOR", "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS")

function run_julia(code; env...)
    e = Dict{String,String}(k => v for (k, v) in ENV if !(k in VARS))
    for (k, v) in env; e[String(k)] = v; end
    cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, e)
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    (ok, String(take!(out)), String(take!(err)))
end
const LOAD = "const LBM_F=Float64; using StaticArrays; include(raw\"$LATTICE\"); include(raw\"$CORE\"); "

@testset "LUDWIG_SST_A1 parsing at load" begin
    ok, out, _ = run_julia(LOAD * "print(SST_A1_F64 === 0.31, ' ', SST_A1 === 0.31f0)")
    @test ok && out == "true true"
    ok, out, _ = run_julia(LOAD * "print(SST_A1_F64 === 0.31, ' ', SST_A1 === 0.31f0)"; LUDWIG_SST_A1="")
    @test ok && out == "true true"
    ok, out, _ = run_julia(LOAD * "print(SST_A1_F64, ' ', SST_A1 === 0.28f0)"; LUDWIG_SST_A1="0.28")
    @test ok && out == "0.28 true"
    for bad in ("abc", "0", "1.2", "-0.3", "NaN")
        ok, _, err = run_julia(LOAD * "print(SST_A1)"; LUDWIG_SST_A1=bad)
        @test !ok && occursin("LUDWIG_SST_A1 must be a number in (0, 1)", err)
    end
end

const MARCH = """
using KernelAbstractions, StaticArrays, LinearAlgebra, TOML, SHA, Dates, Serialization
const LBM_F = Float32
include(raw"$(joinpath(ROOT, "src", "collision", "lattice.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_gen.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_metrics.jl"))")
include(raw"$(joinpath(ROOT, "src", "compressible", "cmesh_solver_ka.jl"))")
const M = CMeshSolverKA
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
g=s.g;inner(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
h=bytes2hex(sha256(reinterpret(UInt8,vcat(vec(inner(s.rho)),vec(inner(s.ux)),vec(inner(s.uy)),vec(inner(s.T)),vec(inner(s.tk)),vec(inner(s.tom)),vec(inner(s.nut))))))
print(h,' ',M.SST_A1,' ',minimum(inner(s.tk))>0&&minimum(inner(s.tom))>0,' ',maximum(inner(s.nut)),' ',all(isfinite,inner(s.rho)))
"""

@testset "Newton march: 0.31 is the default bit for bit, 0.28 lowers the limited eddy viscosity" begin
    r0 = run_julia(MARCH); r31 = run_julia(MARCH; LUDWIG_SST_A1="0.31"); r28 = run_julia(MARCH; LUDWIG_SST_A1="0.28")
    @test r0[1] && r31[1] && r28[1]
    a, b, c = split(r0[2]), split(r31[2]), split(r28[2])
    println("default ", a, "\n0.31    ", b, "\n0.28    ", c)
    @test a[1] == b[1]                                   # bit for bit
    @test a[2] == "0.31" && c[2] == "0.28"
    @test c[1] != a[1]                                   # the option acts
    @test c[3] == "true" && c[5] == "true"               # positive k and omega, finite state
    @test parse(Float64, c[4]) < parse(Float64, a[4])    # the limited eddy viscosity falls
end
