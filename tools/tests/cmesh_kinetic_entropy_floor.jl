# Test of the opt-in entropy scaling of the kinetic flux's face states (environment LUDWIG_KINETIC_ENTROPY_FLOOR,
# src/cmesh/cmesh_flux_core.jl: `_entropy_scaled_face_states`, `_lowmach_shear_entropy_face_states`; 20 Nov 2026). Fresh
# processes, since the switch is read at load:
#   1. parsing: unset or empty gives the sentinel -1 (no scaling); 0.5 is read; non-numbers and values outside [0, 100] are
#      refused;
#   2. unset: `_lowmach_shear_entropy_face_states` returns exactly what `_lowmach_shear_face_states` returns (200 random
#      states, bit for bit);
#   3. set to 0.5: equal states are unchanged; each side keeps its pressure; an isentropic jump is unchanged; a pure entropy
#      jump on a face along the flow at Mach 0.15 is scaled by sqrt((0.5 x 0.15)^2 + 1e-6); a face with normal Mach number
#      1.2 is unchanged; the velocities are those of `_lowmach_shear_face_states`; Float32 states give Float32 states;
#   4. 30 steps of the small-airfoil Newton march with lowmach_shear and the switch at 0.5: finite and physical.
#   julia --startup-file=no --project=src tools/tests/cmesh_kinetic_entropy_floor.jl
using Test
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_AUSM_MINF", "LUDWIG_ROE_ENTROPY_FLOOR", "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS",
              "LUDWIG_PRECOND_LINEAR_DELTA", "LUDWIG_KINETIC_ENTROPY_FLOOR")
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
const STATES = LOAD * """
rng=MersenneTwister(11);same=true;acc=Float64[]
for _ in 1:200
    l=(0.5+rand(rng),randn(rng),randn(rng),0.6+rand(rng));r=(0.5+rand(rng),randn(rng),randn(rng),0.6+rand(rng))
    th=2pi*rand(rng);nx,ny=cos(th),sin(th)
    a=M._lowmach_shear_face_states(l,r,2.0,nx,ny,0.15);b=M._lowmach_shear_entropy_face_states(l,r,2.0,nx,ny)
    global same&=(a===b)||(M.KINETIC_SHEAR_FLOOR!=0.15)
    append!(acc,b[1]...,b[2]...)
end
cs2=2/3;g=1.4;k=(g-1)/g;a0=sqrt(g*cs2);ce=M.KINETIC_ENTROPY_FLOOR
es(l,r,nx,ny)=M._entropy_scaled_face_states(l,r,M._lowmach_shear_face_states(l,r,2.0,nx,ny,0.15)...,2.0,nx,ny,max(ce,0.0))
p(q)=q[1]*cs2*q[4]
# equal states
l=(1.1,0.3,-0.2,0.95);q=es(l,l,0.6,0.8);d_equal=maximum(abs.(q[1].-l))+maximum(abs.(q[2].-l))
# pressures kept, velocities those of the shear correction
l=(1.0,0.15a0,0.01,1.0);r=(0.8,0.12a0,-0.02,1.3);q=es(l,r,0.0,1.0);v=M._lowmach_shear_face_states(l,r,2.0,0.0,1.0,0.15)
d_p=abs(p(q[1])-p(l))+abs(p(q[2])-p(r));d_v=abs(q[1][2]-v[1][2])+abs(q[1][3]-v[1][3])+abs(q[2][2]-v[2][2])+abs(q[2][3]-v[2][3])
# isentropic jump (same T/p^k on both sides): unchanged
pr=1.2;r=(pr^(1/g),0.15a0,0.0,pr^k);l=(1.0,0.15a0,0.0,1.0);q=es(l,r,0.0,1.0);d_isen=abs(q[1][4]-l[4])+abs(q[2][4]-r[4])+abs(q[1][1]-l[1])+abs(q[2][1]-r[1])
# pure entropy jump at equal pressure on a face along the flow, Mach 0.15 on both sides (speeds set from each side's sound speed)
l=(1.0,0.15*sqrt(g*cs2*1.0),0.0,1.0);r=(1/1.2,0.15*sqrt(g*cs2*1.2),0.0,1.2);q=es(l,r,0.0,1.0);ratio=(q[2][4]-q[1][4])/(r[4]-l[4])
# face-normal Mach number 1.2: unchanged
l=(1.0,0.0,1.2a0,1.0);r=(0.9,0.0,1.25a0,1.1);q=es(l,r,0.0,1.0);d_sup=abs(q[1][4]-l[4])+abs(q[2][4]-r[4])
# Float32 in, Float32 out
l32=(1.0f0,0.2f0,0.0f0,1.0f0);r32=(0.9f0,0.2f0,0.0f0,1.1f0);q32=M._entropy_scaled_face_states(l32,r32,l32,r32,2.0f0,0.0f0,1.0f0,0.5)
print(ce,' ',same,' ',bytes2hex(sha256(reinterpret(UInt8,acc))),' ',d_equal,' ',d_p,' ',d_v,' ',d_isen,' ',ratio,' ',d_sup,' ',all(x->x isa Float32,(q32[1]...,q32[2]...)))
"""

@testset "parsing and the scaled face states" begin
    r = Dict(k => run_julia(STATES; LUDWIG_KINETIC_SHEAR_FLOOR="0.15", (k === :unset ? () : (:LUDWIG_KINETIC_ENTROPY_FLOOR => k,))...) for k in (:unset, "", "0.5"))
    for (k, v) in r; println(repr(k), " => ", v[2]); v[1] || println(v[3]); @test v[1]; end
    f(k) = split(r[k][2])
    @test f(:unset)[1] == "-1.0" && f("")[1] == "-1.0" && f("0.5")[1] == "0.5"
    @test f(:unset)[2] == "true" && f("")[2] == "true"            # unset: the shear correction's states, bit for bit
    @test f(:unset)[3] == f("")[3] && f(:unset)[3] != f("0.5")[3]
    v = parse.(Float64, f("0.5")[4:9])
    @test v[1] < 1e-15                                            # equal states unchanged
    @test v[2] < 1e-14                                            # each side keeps its pressure
    @test v[3] == 0                                               # velocities untouched
    @test v[4] < 1e-14                                            # isentropic jump unchanged
    @test isapprox(v[5], sqrt((0.5*0.15)^2 + 1e-6); rtol=1e-9)    # entropy jump scaled by ze on a face along the flow
    @test v[6] < 1e-15                                            # normal Mach number above 1: unchanged
    @test f("0.5")[10] == "true"
    for bad in ("x", "-0.1", "101")
        ok, _, err = run_julia(LOAD * "print(M.KINETIC_ENTROPY_FLOOR)"; LUDWIG_KINETIC_ENTROPY_FLOOR=bad)
        @test !ok && occursin("LUDWIG_KINETIC_ENTROPY_FLOOR must be a number in [0, 100]", err)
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
@testset "small-airfoil march, lowmach_shear, with and without the entropy scaling" begin
    a = run_julia(MARCH; LUDWIG_KINETIC_FLUX="lowmach_shear", LUDWIG_KINETIC_SHEAR_FLOOR="0.15")
    b = run_julia(MARCH; LUDWIG_KINETIC_FLUX="lowmach_shear", LUDWIG_KINETIC_SHEAR_FLOOR="0.15", LUDWIG_KINETIC_ENTROPY_FLOOR="0.5")
    println("unset: ", a[2]); println("0.5:   ", b[2]); a[1] || println(a[3]); b[1] || println(b[3])
    ra = split(a[2]); rb = split(b[2])
    @test a[1] && ra[1] == "true" && ra[2] == "true"
    @test b[1] && rb[1] == "true" && rb[2] == "true"
    @test ra[3] != rb[3]                                          # the switch acts
    # 30 steps on a 48 x 20 mesh are not a converged solution (20 Nov 2026: C_L 0.255 unset, 0.367 at 0.5), so only a
    # sanity bound is tested here; the accuracy is checked by converged runs.
    @test 0 < parse(Float64, ra[3]) < 1 && 0 < parse(Float64, rb[3]) < 1
end
