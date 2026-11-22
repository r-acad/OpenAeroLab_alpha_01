# Test of the opt-in compressibility correction of the Spalart-Allmaras model of the Newton-Krylov march ("SA-comp":
# the sink -C5 nt^2 / a^2 (du_i/dx_j)(du_i/dx_j), C5 = 3.5; src/compressible/cmesh_steady_newton_sa_ka.jl; 22 Nov 2026),
# on the small airfoil of tools/tests/cmesh_newton_sa.jl at Mach 0.75:
#   1. LUDWIG_SA_COMP at load (fresh processes): unset, empty and 0 give 0.0; 3.5 is read; non-numbers and negative
#      values are refused; the drivers' default rule newton_sa_comp_default (3.5 from Mach 0.6 up, 0 below, the
#      environment's value when set);
#   2. set_newton_sa!(s; comp): a negative constant is refused; comp = 0 gives the coefficients of the default bit for bit;
#   3. on a marched state, the correction's diagonal and source against an independent evaluation at every cell (C5, the
#      four velocity gradients, a^2 = 1.4 R T), and nothing else changes; no negative coefficient;
#   4. a march with comp = 3.5 stays finite and positive, converges its SA equation, and its largest eddy viscosity is
#      below the standard model's.
#   julia --startup-file=no --project=src tools/tests/cmesh_sa_comp.jl
using Test, KernelAbstractions, StaticArrays, LinearAlgebra
const LBM_F = Float32
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const VARS = ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_SST_A1",
              "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS", "LUDWIG_SA_COMP")
withenv((v => nothing for v in VARS)...) do
    include(joinpath(ROOT, "src", "collision", "lattice.jl"))
    include(joinpath(ROOT, "src", "cmesh", "cmesh_gen.jl"))
    include(joinpath(ROOT, "src", "cmesh", "cmesh_metrics.jl"))
    include(joinpath(ROOT, "src", "compressible", "cmesh_solver_ka.jl"))
end
const M = CMeshSolverKA

function run_julia(code; env...)
    e = Dict{String,String}(k => v for (k, v) in ENV if !(k in VARS))
    for (k, v) in env; e[String(k)] = v; end
    cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`, e)
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    (ok, String(take!(out)), String(take!(err)))
end
const LOAD = """
using KernelAbstractions, StaticArrays, LinearAlgebra, TOML, SHA, Dates, Serialization
const LBM_F = Float32
include(raw"$(joinpath(ROOT, "src", "collision", "lattice.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_gen.jl"))")
include(raw"$(joinpath(ROOT, "src", "cmesh", "cmesh_metrics.jl"))")
include(raw"$(joinpath(ROOT, "src", "compressible", "cmesh_solver_ka.jl"))")
print(CMeshSolverKA.SA_COMP_C5, ' ', CMeshSolverKA.newton_sa_comp_default(0.3), ' ', CMeshSolverKA.newton_sa_comp_default(0.76))
"""

@testset "LUDWIG_SA_COMP at load" begin
    @test M.SA_COMP_C5 === 0.0
    @test M.newton_sa_comp_default(0.59) == 0.0 && M.newton_sa_comp_default(0.6) == 3.5 && M.newton_sa_comp_default(0.8) == 3.5
    # constant, rule at Mach 0.3, rule at Mach 0.76: unset or empty leaves the rule; a set value (0 included) overrides it
    for (val, want) in ((nothing, "0.0 0.0 3.5"), ("", "0.0 0.0 3.5"), ("0", "0.0 0.0 0.0"), ("3.5", "3.5 3.5 3.5"), ("2", "2.0 2.0 2.0"))
        ok, out, err = val === nothing ? run_julia(LOAD) : run_julia(LOAD; LUDWIG_SA_COMP=val)
        ok || println(err)
        @test ok && out == want
    end
    for bad in ("abc", "-1", "NaN", "Inf")
        ok, _, err = run_julia(LOAD; LUDWIG_SA_COMP=bad)
        @test !ok && occursin("LUDWIG_SA_COMP must be a non-negative number", err)
    end
end

function small_nodes()
    xs = [0.5 * (1 - cospi(k / 24)) for k in 0:24]
    yt(x) = x == 1.0 ? 0.0 : 5 * 0.12 * (0.2969 * sqrt(x) - 0.126x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
    foil = CMeshGen.AirfoilPts(vcat(reverse(xs), xs[2:end]), vcat(-reverse(yt.(xs)), yt.(xs[2:end])))
    mesh = CMeshGen.generate_cmesh(foil; n_foil=48, n_wake=12, n_normal=20, dn1=0.003, growth_max=1.8, R_ff=20.0, L_wake=20.0,
                                   smooth_iters=60, bl_freeze=5)
    (X=mesh.X, Y=mesh.Y, NIW=mesh.NIW, NIF=mesh.NIF, NI=mesh.NI, NJ=mesh.NJ)
end
const ND = small_nodes()
function base()
    T = Float64
    met = CMeshMetrics.build_metrics(ND.X, ND.Y, ND.NIW, ND.NIF; trip_upper=0.0, trip_lower=0.0, scalar_type=T)
    cx, cy, cz, w, _, _ = build_d3q39_static(T)
    s = M.build_sol_ka(KernelAbstractions.CPU(), met; drot=T(2), cxv=cx, cyv=cy, czv=cz, wv=w, scalar_type=T)
    s.wall_flux = true; s.fullvisc = Int32(1)
    M.set_airfoil_muscl_ka!(s, ND.X, ND.Y; limiter=:venkat_chord, smooth_coefficient=0.2f0)
    M.set_freestream_ka!(s, 0.75, 3.0); s.nu_lam = hypot(s.uxi, s.uyi) / 1e5
    M.set_sst_ka!(s); M.applyBC_ka!(s, Int32(2)); M.prepare_dt_ka!(s, 0.45f0)
    s
end
function steady(s; nsteps=80)
    m = M.newton_rans_init(s; cfl=5.0, agg=(4, 4))
    M.newton_rans_march!(s, m; nsteps, cflmax=1e3, growth=1.5, every=10, quiet=true, rre=(3, 8), load_tol=1e-9, window=10,
                         blocks=:roe, delta=0.3, lintol=0.05, maxit=60)
    s
end
fields(s) = (s.rho, s.ux, s.uy, s.T, s.tk, s.tom, s.nut)
inner(s, a) = Array(view(a, s.g+1:s.g+s.NI, s.g+1:s.g+s.NJ))
coeffs(s) = (st = M._NEWTON_SA[s]; M._newton_sst_bc!(s); M._newton_sa_coeffs!(s, st.coef, st.geo);
             c = st.coef; map(copy, (c.akW, c.akE, c.akS, c.akN, c.dk, c.sk, c.sf2)))

const S0 = steady(M.set_newton_sa!(base()))                       # the standard model at Mach 0.75
"A solver with the correction constant `comp`, holding S0's state."
function on_state(comp)
    s = comp === nothing ? M.set_newton_sa!(base()) : M.set_newton_sa!(base(); comp)
    for (a, b) in zip(fields(s), fields(S0)); copyto!(a, b); end
    s
end

@testset "registration" begin
    @test_throws ArgumentError M.set_newton_sa!(base(); comp=-1.0)
    @test_throws ArgumentError M.set_newton_sa!(base(); comp=NaN)
    @test M._NEWTON_SA[S0].comp == 0.0
    @test M._NEWTON_SA[on_state(3.5)].comp == 3.5
    @test all(a == b for (a, b) in zip(coeffs(on_state(nothing)), coeffs(on_state(0.0))))    # comp = 0: bit for bit
    @test all(a == b for (a, b) in zip(coeffs(S0), coeffs(on_state(0.0))))
end

@testset "the correction against an independent evaluation" begin
    s = on_state(3.5); c0 = coeffs(S0); c1 = coeffs(s); q = M._NEWTON_SA[s].geo; g = s.g
    @test all(c0[k] == c1[k] for k in (1, 2, 3, 4, 7))            # neighbour coefficients and the laminar viscosity unchanged
    worst = 0.0; largest = 0.0; nneg = 0
    for j in 1:s.NJ, i in 1:s.NI
        ia, ja = i + g, j + g
        J = q.xxi[i, j] * q.yet[i, j] - q.xet[i, j] * q.yxi[i, j]
        grad(f) = (a = (f[ia+1, ja] - f[ia-1, ja]) / 2; b = (f[ia, ja+1] - f[ia, ja-1]) / 2;
                   ((a * q.yet[i, j] - b * q.yxi[i, j]) / J, (-a * q.xet[i, j] + b * q.xxi[i, j]) / J))
        (ux, uy), (vx, vy) = grad(s.ux), grad(s.uy); n0 = max(s.tk[ia, ja], 0.0)
        a2 = 1.4 * (2 / 3) * s.T[ia, ja]                           # the speed of sound squared of this gas (gamma 1.4, R = 2/3)
        sink = 3.5 * n0^2 / a2 * (ux^2 + uy^2 + vx^2 + vy^2)       # the term of the reference, at the current nt
        got_d = c1[5][i, j] - c0[5][i, j]; got_s = c1[6][i, j] - c0[6][i, j]
        scale = abs(c0[5][i, j]) * n0 + abs(c0[6][i, j]) + sink + 1e-300
        worst = max(worst, abs(got_d * n0 - 2sink) / scale, abs(got_s - sink) / scale)
        # at the current nt the system's right side minus its diagonal term changes by -sink: the equation gains the sink
        worst = max(worst, abs((got_s - got_d * n0) + sink) / scale)
        largest = max(largest, sink / (abs(c0[6][i, j]) + 1e-300))
        nneg += count(<(0), (c1[5][i, j], c1[6][i, j]))
    end
    println("SA-comp: largest relative difference ", worst, "; the sink reaches ", largest, " of the standard source")
    @test worst < 1e-10
    @test nneg == 0
    @test largest > 1e-3                                           # the term is present on this state
end

@testset "a march with the correction" begin
    s = steady(M.set_newton_sa!(base(); comp=3.5))
    d = M.steady_airfoil_diagnostics_ka(s; corrected_wall_metric=true); d0 = M.steady_airfoil_diagnostics_ka(S0; corrected_wall_metric=true)
    n1 = maximum(inner(s, s.nut)); n0 = maximum(inner(S0, S0.nut)); cl, cd = M.loads_ka(s); cl0, cd0 = M.loads_ka(S0)
    println("Mach 0.75, 3 deg: standard CL ", cl0, " CD ", cd0, ", max nu_t ", n0, " (SA residual ", d0.turb_k_equation_l2, "); SA-comp CL ", cl, " CD ", cd,
            ", max nu_t ", n1, " (SA residual ", d.turb_k_equation_l2, ")")
    @test all(isfinite, inner(s, s.rho)) && all(isfinite, inner(s, s.nut))
    @test minimum(inner(s, s.tk)) >= M._SA_FLOOR
    @test n1 < n0                                                  # the correction lowers the eddy viscosity
    @test d.turb_k_equation_l2 < 100 * max(d0.turb_k_equation_l2, 1e-12) || d.turb_k_equation_l2 < 1e-6
end
