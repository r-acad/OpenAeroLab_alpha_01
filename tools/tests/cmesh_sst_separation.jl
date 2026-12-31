# Test of the opt-in separation correction of the compressible solver's SST model (environment LUDWIG_SST_SEPARATION, src/cmesh/cmesh_flux_core.jl; 31 Dec 2026):
#   1. parsing at load: unset, empty and off give none; the published numbers and a set of one's own are read; anything else is refused;
#   2. the share of the correction equals the low-speed solver's (solvers/pbcav_s1030/src/pbcav/turbulence.jl) at 20,000 random cells, abrupt and spread;
#   3. over a flat wall it acts where the flow slows and the limiter is active, and nowhere else: not where the flow speeds up, not in the wake, not where the limiter is off;
#   4. fresh processes, 60 Newton steps of a small airfoil at 14 degrees: off is the default bit for bit (state hash); the correction changes the state and keeps it
#      finite with positive k and omega, and lowers the lift.
#   5. the two-block mesh with a real base: its own test (cmesh_steady_newton_pair.jl) passes with the correction on; there the two kernels are compared.
#   julia --startup-file=no --project=src tools/tests/cmesh_sst_separation.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const LATTICE = joinpath(ROOT, "src", "collision", "lattice.jl")
const CORE = joinpath(ROOT, "src", "cmesh", "cmesh_flux_core.jl")
const LOWSPEED = joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav", "turbulence.jl")
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1", "LUDWIG_SST_LIMITER_BAND", "LUDWIG_SST_SEPARATION",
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
together(jobs) = map(fetch, [Threads.@spawn(run_julia(code; LUDWIG_SST_SEPARATION=v)) for (code, v) in jobs])      # an empty value counts as unset

@testset "LUDWIG_SST_SEPARATION parsing at load" begin
    code = LOAD * "print(SST_SEPARATION)"; good = ("" => "(0.0, 0.0, 0.0)", "off" => "(0.0, 0.0, 0.0)", "griffin2026" => "(0.275, -0.0005, 0.0)", "0.28,-1e-3,0.5" => "(0.28, -0.001, 0.5)")
    for (r, g) in zip(together([(code, g[1]) for g in good]), good); @test r[1] && r[2] == g[2]; end
    for r in together([(code, b) for b in ("on", "0.275", "0.4,-5e-4,0", "0.275,5e-4,0", "0.275,-5e-4,3")]); @test !r[1] && occursin("LUDWIG_SST_SEPARATION must be", r[3]); end
end

const SHARE = LOAD * """
using Random; Random.seed!(1); src = replace(read(raw"$LOWSPEED", String), "\\r\\n" => "\\n"); L = Module(:L)
for name in ("sst_separation_sensor", "sst_separation_a1"); a = findfirst("@inline function " * name, src)[1]; b = last(findnext("\\nend", src, a)); Core.eval(L, Meta.parse(src[a:b])); end
worst = 0.0; acts = 0
for _ in 1:20000
    d = 10.0^(-3rand()); nu = 10.0^(-7 + 3rand()); u, v = randn(2); g = 10.0^(3rand()) .* randn(4); a = 2pi*rand(); n = (cos(a), sin(a))
    lam, crit = Base.invokelatest(L.sst_separation_sensor, d, nu, u, v, g..., n..., SST_SEPARATION[2]); a1 = Base.invokelatest(L.sst_separation_a1, lam, crit, SST_SEPARATION[1], SST_SEPARATION[3])
    s = _sst_separation_share(d, nu, u, v, g..., n...); global worst = max(worst, abs(0.31 + s*(SST_SEPARATION[1] - 0.31) - a1)); global acts += s > 0
end
print(worst < 1e-12, ' ', 1000 < acts < 19000, ' ', worst, ' ', acts)
"""
@testset "the share equals the low-speed solver's" begin
    for r in together([(SHARE, v) for v in ("griffin2026", "0.275,-5e-4,0.6")]); println(r[1] ? r[2] : r[3]); @test r[1] && startswith(r[2], "true true"); end
end

# a wall along x under columns 3 to 6 of 8, cells of 1 by 0.1; the speed upwards grows with the height (the stream slows) or falls
const WALL = LOAD * """
NI, NJ, NIW, NIF = 8, 5, 2, 4; h = 0.1; y = [(j - 0.5)*h for _ in 1:NI, j in 1:NJ]; Sx = zeros(NI, NJ + 1); Sy = ones(NI, NJ + 1); nu = 1e-3
at(i, j, c; w=1.0, sf=2.0) = _sst_separated(sf, w, nu, 1.0, c*y[i, j], -c, 5.0, 0.0, c, y, Sx, Sy, 1.0, 0.0, 0.0, h, h, i, j, NI, NJ, NIW, NIF, Int32(1))
print(join([all(at(i, j, 3.0) ≈ 2.0*0.31/0.275 for i in 3:6, j in 2:4), all(at(i, j, -3.0) == 2.0 for i in 1:NI, j in 1:NJ), all(at(i, j, 3.0) == 2.0 for i in (1, 2, 7, 8), j in 1:NJ),
            all(at(i, j, 3.0; w=7.0) == 2.0 for i in 1:NI, j in 1:NJ), at(4, 3, 3.0f0; w=1.0f0, sf=2.0f0) isa Float32], ' '))
"""
@testset "over a wall, in a slowing stream, where the limiter acts" begin
    r, = together([(WALL, "griffin2026")]); println(r[1] ? r[2] : r[3]); @test r[1] && r[2] == "true true true true true"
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
M.set_freestream_ka!(s,.15,14.);s.nu_lam=hypot(s.uxi,s.uyi)/1e5
M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0);M.sst_step_ka!(s;corrected_wall_metric=true)
m=M.newton_rans_init(s;cfl=5.,agg=(4,4))
M.newton_rans_march!(s,m;nsteps=60,cflmax=1e3,growth=1.5,every=10,quiet=true,rre=(3,8),blocks=:roe,delta=.3,lintol=.3,maxit=60,load_tol=1e-9,window=10)
g=s.g;inner(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
h=bytes2hex(sha256(reinterpret(UInt8,vcat(vec(inner(s.rho)),vec(inner(s.ux)),vec(inner(s.uy)),vec(inner(s.T)),vec(inner(s.tk)),vec(inner(s.tom)),vec(inner(s.nut))))))
print(h,' ',minimum(inner(s.tk))>0&&minimum(inner(s.tom))>0&&all(isfinite,inner(s.rho)),' ',M.loads_ka(s))
"""
@testset "march: off is the default bit for bit, the correction lowers the lift near the stall" begin
    r = together([(MARCH, v) for v in ("", "off", "griffin2026")]); foreach(x -> println(x[1] ? x[2] : x[3]), r); @test all(first, r)
    a, b, c = (split(x[2], ' '; limit=3) for x in r); cl(x) = parse(Float64, match(r"-?[0-9.]+(e-?[0-9]+)?", x[3]).match)
    @test a[1] == b[1] && c[1] != a[1] && a[2] == c[2] == "true"
    @test cl(c) < cl(a)
end
@testset "two-block mesh with the correction on" begin
    r, = together([("include(raw\"$(joinpath(@__DIR__, "cmesh_steady_newton_pair.jl"))\")", "griffin2026")]); r[1] || println(r[2], r[3]); @test r[1]
end
