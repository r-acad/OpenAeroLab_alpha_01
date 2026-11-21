# Test of the opt-in exponential scheme of the turbulence model's advection in the Newton march (environment
# LUDWIG_TURB_ADVECTION, src/cmesh/cmesh_flux_core.jl; 21 Nov 2026):
#   1. parsing at load: unset, empty or "upwind" is the upwind scheme; "exponential" (any case) is read; another value
#      is refused;
#   2. the functions: B(0) = 1, B(-P) - B(P) = P, B positive and decreasing, continuous across the switch to its series,
#      the limits -P and 0 for large |P|, the argument type kept; the face coefficient D B(U/D) is D - U/2 for small
#      U/D, max(-U, 0) without diffusion, and the two coefficients of a face pair differ by U;
#   3. fresh processes, 30 Newton steps of the small-airfoil march with SST and with Spalart-Allmaras: unset and
#      "upwind" give the same state (hash); "exponential" changes the state and keeps it finite (SST: k and omega
#      positive).
#   julia --startup-file=no --project=src tools/tests/cmesh_turb_advection.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const LATTICE = joinpath(ROOT, "src", "collision", "lattice.jl")
const CORE = joinpath(ROOT, "src", "cmesh", "cmesh_flux_core.jl")
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_SST_LIMITER_BAND", "LUDWIG_TURB_ADVECTION", "LUDWIG_AUSM_MINF", "LUDWIG_ROE_ENTROPY_FLOOR",
              "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS", "TEST_MODEL")

function run_julia(code; env...)
    e = Dict{String,String}(k => v for (k, v) in ENV if !(k in VARS))
    for (k, v) in env; e[String(k)] = v; end
    cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, e)
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    (ok, String(take!(out)), String(take!(err)))
end
const LOAD = "const LBM_F=Float64; using StaticArrays; include(raw\"$LATTICE\"); include(raw\"$CORE\"); "

@testset "LUDWIG_TURB_ADVECTION parsing at load" begin
    for (v, want) in ((nothing, "false"), ("", "false"), ("upwind", "false"), ("exponential", "true"), ("Exponential", "true"))
        ok, out, _ = v === nothing ? run_julia(LOAD * "print(TURB_ADVECTION_EXP)") :
                                     run_julia(LOAD * "print(TURB_ADVECTION_EXP)"; LUDWIG_TURB_ADVECTION=v)
        @test ok && out == want
    end
    for bad in ("central", "exp", "1")
        ok, _, err = run_julia(LOAD * "print(TURB_ADVECTION_EXP)"; LUDWIG_TURB_ADVECTION=bad)
        @test !ok && occursin("LUDWIG_TURB_ADVECTION must be upwind or exponential", err)
    end
end

const FUNC = LOAD * """
B = _turb_bernoulli; c = _turb_expcoef; flags = Bool[]
ps = vcat(-60.0, -7.5, -1.0, -1e-2, -1.001e-3, -9.99e-4, -1e-7, 1e-7, 9.99e-4, 1.001e-3, 1e-2, 1.0, 7.5, 60.0)
push!(flags, B(0.0) === 1.0)
push!(flags, all(abs(B(-p) - B(p) - p) <= 1e-13 * max(1, abs(p)) for p in ps))
push!(flags, all(B(p) > 0 for p in ps) && issorted([B(p) for p in ps]; rev=true))
push!(flags, abs(B(1e-3 * (1 - 1e-12)) - B(1e-3 * (1 + 1e-12))) < 1e-14)       # across the switch to the series
push!(flags, isapprox(B(-60.0), 60.0; rtol=1e-14) && B(60.0) < 1e-24 && B(100.0) === 0.0 && B(-1e6) == 1e6)
push!(flags, B(0.3f0) isa Float32 && B(-200f0) === 200f0 && B(200f0) === 0f0)
push!(flags, isapprox(c(2.0, 1e-3), 2.0 - 0.5e-3 + 1e-6 / 24; rtol=1e-12) && c(0.0, -0.7) === 0.7 && c(0.0, 0.7) === 0.0)
push!(flags, all(abs(c(D, U) - c(D, -U) + U) <= 1e-13 * max(D, abs(U)) for D in (1e-9, 0.3, 4.0), U in (-5.0, -1e-4, 2e-3, 3.0)))
push!(flags, all(c(D, U) >= max(-U, 0.0) && c(D, U) <= D + max(-U, 0.0) + 1e-15 for D in (1e-9, 0.3, 4.0), U in (-5.0, -1e-4, 2e-3, 3.0)))
push!(flags, c(1f0, 0.2f0) isa Float32 && isfinite(c(1e-300, 5.0)) && c(1e-300, -5.0) == 5.0)
print(join(flags, ' '))
"""

@testset "the Bernoulli function and the face coefficient" begin
    ok, out, err = run_julia(FUNC)
    ok || println(err)
    println(out)
    @test ok && out == join(fill("true", 10), ' ')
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
M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
sa=get(ENV,"TEST_MODEL","sst")=="sa"
sa ? M.set_newton_sa!(s) : M.sst_step_ka!(s;corrected_wall_metric=true)
m=M.newton_rans_init(s;cfl=5.,agg=(4,4))
M.newton_rans_march!(s,m;nsteps=30,cflmax=1e3,growth=1.5,every=10,quiet=true,rre=(3,8),blocks=:roe,delta=.3,lintol=.3,maxit=60,load_tol=1e-9,window=10)
g=s.g;inner(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
h=bytes2hex(sha256(reinterpret(UInt8,vcat(vec(inner(s.rho)),vec(inner(s.ux)),vec(inner(s.uy)),vec(inner(s.T)),vec(inner(s.tk)),vec(inner(s.tom)),vec(inner(s.nut))))))
fin=all(isfinite,inner(s.rho))&&all(isfinite,inner(s.tk))&&all(isfinite,inner(s.nut))
print(h,' ',M.TURB_ADVECTION_EXP,' ',minimum(inner(s.tk))>(sa ? -1e-12 : 0.0)&&minimum(inner(s.tom))>0,' ',maximum(inner(s.nut)),' ',fin)
"""

for model in ("sst", "sa")
    @testset "Newton march, $model: upwind is the default bit for bit, exponential changes the state and keeps it valid" begin
        r0 = run_julia(MARCH; TEST_MODEL=model); ru = run_julia(MARCH; TEST_MODEL=model, LUDWIG_TURB_ADVECTION="upwind")
        re = run_julia(MARCH; TEST_MODEL=model, LUDWIG_TURB_ADVECTION="exponential")
        for r in (r0, ru, re); r[1] || println(r[3]); end
        @test r0[1] && ru[1] && re[1]
        a, b, c = split(r0[2]), split(ru[2]), split(re[2])
        println(model, " unset       ", a, "\n", model, " upwind      ", b, "\n", model, " exponential ", c)
        @test a[1] == b[1]                                   # bit for bit
        @test a[2] == "false" && c[2] == "true"
        @test c[1] != a[1]                                   # the option acts
        @test c[3] == "true" && c[5] == "true"               # valid model variables, finite state
        @test abs(parse(Float64, c[4]) / parse(Float64, a[4]) - 1) < 0.2    # the largest eddy viscosity moves by less than 20 %
    end
end
