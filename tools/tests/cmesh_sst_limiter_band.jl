# Test of the opt-in smooth form of the SST eddy-viscosity limiter (environment LUDWIG_SST_LIMITER_BAND,
# src/cmesh/cmesh_flux_core.jl; 21 Nov 2026):
#   1. parsing at load: unset or empty gives 0 (the plain max); a valid value is read; a non-number or a value outside
#      (0, 1) is refused;
#   2. the function: unset it is max(a, b) bit for bit; with a band delta it is max(a, b) exactly outside |b/a - 1| < delta,
#      continuous in value and slope at both ends of the band, between max(a, b) and (1 + delta/4) max(a, b) inside it,
#      and keeps the argument type (Float32 in the kernels);
#   3. fresh processes, 30 Newton steps of the small-airfoil march (SST, default form): unset and empty give the same
#      state (hash); a band of 0.2 changes the state and keeps it finite with positive k and omega.
#   julia --startup-file=no --project=src tools/tests/cmesh_sst_limiter_band.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const LATTICE = joinpath(ROOT, "src", "collision", "lattice.jl")
const CORE = joinpath(ROOT, "src", "cmesh", "cmesh_flux_core.jl")
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_SST_LIMITER_BAND", "LUDWIG_AUSM_MINF", "LUDWIG_ROE_ENTROPY_FLOOR",
              "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS")

function run_julia(code; env...)
    e = Dict{String,String}(k => v for (k, v) in ENV if !(k in VARS))
    for (k, v) in env; e[String(k)] = v; end
    cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, e)
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    (ok, String(take!(out)), String(take!(err)))
end
const LOAD = "const LBM_F=Float64; using StaticArrays; include(raw\"$LATTICE\"); include(raw\"$CORE\"); "

@testset "LUDWIG_SST_LIMITER_BAND parsing at load" begin
    ok, out, _ = run_julia(LOAD * "print(SST_LIMITER_BAND_F64 === 0.0)")
    @test ok && out == "true"
    ok, out, _ = run_julia(LOAD * "print(SST_LIMITER_BAND_F64 === 0.0)"; LUDWIG_SST_LIMITER_BAND="")
    @test ok && out == "true"
    ok, out, _ = run_julia(LOAD * "print(SST_LIMITER_BAND_F64)"; LUDWIG_SST_LIMITER_BAND="0.2")
    @test ok && out == "0.2"
    for bad in ("abc", "0", "1", "1.2", "-0.3", "NaN")
        ok, _, err = run_julia(LOAD * "print(SST_LIMITER_BAND_F64)"; LUDWIG_SST_LIMITER_BAND=bad)
        @test !ok && occursin("LUDWIG_SST_LIMITER_BAND must be a number in (0, 1)", err)
    end
end

# Prints one line of true/false flags and the largest excess over max(a, b) relative to it.
const FUNC = LOAD * """
f = _sst_limiter_max; d = SST_LIMITER_BAND_F64
flags = Bool[]
if d == 0
    push!(flags, all(f(a, b) === max(a, b) for a in (0.0, 1e-9, 0.3, 2.0, 7.5), b in (0.0, 1e-9, 0.31, 2.0, 9.0)))
    push!(flags, all(f(a, b) === max(a, b) for a in (0f0, 0.3f0, 2f0), b in (0f0, 0.31f0, 2f0, 9f0)))
    print(join(flags, ' '), " 0.0")
else
    a = 2.5
    out = vcat(range(0.0, 1 - d, 41), range(1 + d, 4.0, 41))                 # outside the band: the max exactly
    push!(flags, all(f(a, r * a) === max(a, r * a) for r in out))
    push!(flags, f(a, (1 - d) * a) == a && isapprox(f(a, (1 + d) * a), (1 + d) * a; rtol=1e-15))   # value at the ends
    h = 1e-6                                                                  # slope with respect to b at the ends
    sl(r) = (f(a, (r + h) * a) - f(a, (r - h) * a)) / (2h * a)
    push!(flags, abs(sl(1 - d + 2h)) < 1e-4 && abs(sl(1 + d - 2h) - 1) < 1e-4)
    push!(flags, abs(sl(1 - d - 2h)) < 1e-12 && abs(sl(1 + d + 2h) - 1) < 1e-9)
    inside = range(1 - d, 1 + d, 201)
    ex = [f(a, r * a) / max(a, r * a) - 1 for r in inside]
    push!(flags, all(>=(-1e-15), ex) && maximum(ex) <= d / 4 + 1e-15 && isapprox(maximum(ex), d / 4; rtol=1e-12))
    push!(flags, issorted([f(a, r * a) for r in range(0.0, 4.0, 801)]))       # monotone in b
    push!(flags, f(2.5f0, 2.6f0) isa Float32 && f(2.5f0, 9f0) === 9f0 && f(2.5f0, 0.1f0) === 2.5f0)
    push!(flags, f(0.0, 3.0) === 3.0 && f(0f0, 0f0) === 0f0)                  # no division by a zero first argument
    print(join(flags, ' '), ' ', maximum(ex))
end
"""

@testset "the limiter function" begin
    ok, out, err = run_julia(FUNC)
    ok || println(err)
    @test ok && out == "true true 0.0"
    for d in ("0.2", "0.05")
        ok, out, err = run_julia(FUNC; LUDWIG_SST_LIMITER_BAND=d)
        ok || println(err)
        p = split(out)
        println("band ", d, ": ", out)
        @test ok && length(p) == 9 && all(==("true"), p[1:8])
        @test isapprox(parse(Float64, p[9]), parse(Float64, d) / 4; rtol=1e-10)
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
print(h,' ',M.SST_LIMITER_BAND_F64,' ',minimum(inner(s.tk))>0&&minimum(inner(s.tom))>0,' ',maximum(inner(s.nut)),' ',all(isfinite,inner(s.rho)))
"""

@testset "Newton march: unset and empty agree bit for bit, a band changes the state and keeps it valid" begin
    r0 = run_julia(MARCH); re = run_julia(MARCH; LUDWIG_SST_LIMITER_BAND=""); rb = run_julia(MARCH; LUDWIG_SST_LIMITER_BAND="0.2")
    for r in (r0, re, rb); r[1] || println(r[3]); end
    @test r0[1] && re[1] && rb[1]
    a, b, c = split(r0[2]), split(re[2]), split(rb[2])
    println("unset ", a, "\nempty ", b, "\n0.2   ", c)
    @test a[1] == b[1]                                   # bit for bit
    @test a[2] == "0.0" && c[2] == "0.2"
    @test c[1] != a[1]                                   # the option acts
    @test c[3] == "true" && c[5] == "true"               # positive k and omega, finite state
    @test abs(parse(Float64, c[4]) / parse(Float64, a[4]) - 1) < 0.2    # the largest eddy viscosity moves by less than 20 %
end
