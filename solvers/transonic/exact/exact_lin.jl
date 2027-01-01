# Stage 20 (development notes section 58): the exact linearisation of the steady RANS system of the Newton-Krylov airfoil march,
# for direct Newton solves, the stability spectrum and adjoint sensitivities. Private tool; the public solver is only called.
#
# The steady system G(q) = 0. Unknowns per cell, in the solver's own variables: q = (rho, u, v, T, k, omega); optionally one
# more unknown, the strength Gamma of the far-field point vortex. The eddy viscosity is algebraic (the formula at the end of
# newton_sst_implicit_lines!). Equations per cell:
#   1-4  the flux balances of _raw_residual_ka! (V dU/dt = -R);
#   5-6  the SST equations in the form whose root the march's implicit step finds: its assembled scalar systems
#        (_k_newton_sst_system!) at infinite pseudo-time step, r = A(q) phi - rhs(q), per unit volume; in the two wall rows
#        the omega equation is omega - 6 nu/(beta1 d^2) = 0;
#   last Gamma - 0.5 |u_inf| C_L(q) = 0 (the fixed point of the march's vortex relaxation).
# Layout of a vector: index (v, i, j) -> v + 6 ((i-1) + NI (j-1)); Gamma last.
#
# The flux setting (LUDWIG_KINETIC_FLUX and the floors; unset: the app's, ../flux_default.jl) and the SST form are read from the
# environment when the solver module loads, so one Julia process linearises one flux. load_job warns when the job ran with another.
#   include("exact_lin.jl") after setting ENV; L = load_job("results/<tag>"; level = 1 | 2 | 4)
using Printf, Serialization, TOML, LinearAlgebra, SparseArrays, Statistics
using KernelAbstractions, StaticArrays
isdefined(Main, :FastLU) || include(joinpath(@__DIR__, "..", "..", "shared", "linear", "fast_lu.jl")); using .FastLU          # direct_lu: the factors of the exact matrix
const LBM_F = Float32
const CAMPAIGN = normpath(joinpath(@__DIR__, ".."))
const REPO_PUBLIC = normpath(joinpath(CAMPAIGN, "..", ".."))
# STAGE20_REPO (21 Nov 2026): the solver source of another checkout or copy (a folder holding src/), for trying solver changes;
# unset: the public repository, as before.
const REPO = normpath(get(ENV, "STAGE20_REPO", REPO_PUBLIC))
const REFDIR = joinpath(REPO_PUBLIC, "apps", "airfoil_web", "data", "references")
include(joinpath(@__DIR__, "..", "flux_default.jl")); flux_default!()      # the app's face flux unless LUDWIG_KINETIC_FLUX names one
include(joinpath(REPO, "src", "collision", "lattice.jl"))
include(joinpath(REPO, "src", "cmesh", "cmesh_gen.jl"))
include(joinpath(REPO, "src", "cmesh", "cmesh_metrics.jl"))
include(joinpath(REPO, "src", "compressible", "cmesh_solver_ka.jl"))
const M = CMeshSolverKA
const KA = KernelAbstractions
const NV = 6
# Unknowns per cell (3 Dec 2026): NV = 6 for SST and SA jobs (the folder's layout; tools that only meet those keep using NV), 7 for a
# job with the AFT transition model (rho, ux, uy, T, nt, n, g: SA's trivial omega row is dropped; drive_case.jl TRANS=aft and the
# public worktree's cmesh_steady_newton_aft_ka.jl). Code that may meet an AFT job uses nv(L).
aft_on(L) = isdefined(M, :newton_aft_on) && M.newton_aft_on(L.s)
nv(L) = aft_on(L) ? 7 : NV
const _AFTWORK = IdDict{Any,Any}()
aftwork(L) = get!(() -> (rn=zeros(L.s.NI, L.s.NJ), rg=zeros(L.s.NI, L.s.NJ), cn=zeros(L.s.NI, L.s.NJ), cg=zeros(L.s.NI, L.s.NJ)), _AFTWORK, L)
"The cell fields of the unknowns, in order."
unknown_fields(L) = aft_on(L) ? (L.s.rho, L.s.ux, L.s.uy, L.s.T, L.s.tk, M._NEWTON_AFT[L.s].n, M._NEWTON_AFT[L.s].g) :
                                (L.s.rho, L.s.ux, L.s.uy, L.s.T, L.s.tk, L.s.tom)
"""Register the AFT transition model on a fresh solver from the settings a job stored (summary "transition"), if it has them.
Environment AFT_FCRITW_OVERRIDE / AFT_ONSETW_OVERRIDE / AFT_H12W_OVERRIDE / AFT_DMAX_OVERRIDE / AFT_DPROD_OVERRIDE / AFT_OMEGAEPS_OVERRIDE / AFT_C1_OVERRIDE (diagnostics, 3 Dec 2026): other switch widths than the job's (a different
model: the job's state is then a start, not a solution)."""
function register_aft!(s, nd, tr)
    tr === nothing && return s
    startswith(string(tr["model"]), "aft") || return s
    fw = parse(Float64, get(ENV, "AFT_FCRITW_OVERRIDE", string(tr["fcrit_width"])))
    ow = parse(Float64, get(ENV, "AFT_ONSETW_OVERRIDE", string(get(tr, "onset_width", 0.0))))
    hw = parse(Float64, get(ENV, "AFT_H12W_OVERRIDE", string(get(tr, "h12_width", 0.0))))
    dm = parse(Float64, get(ENV, "AFT_DMAX_OVERRIDE", string(get(tr, "dmax", 0.0))))
    dp = parse(Float64, get(ENV, "AFT_DPROD_OVERRIDE", string(get(tr, "dprod", 0.0))))
    oe = parse(Float64, get(ENV, "AFT_OMEGAEPS_OVERRIDE", string(get(tr, "omega_eps", 0.0))))
    M.set_newton_aft!(s, nd.X, nd.Y; ncrit=Float64(tr["ncrit"]), variant=Symbol(tr["model"]), fcrit_width=fw, onset_width=ow, h12_width=hw, dmax=dm, dprod=dp, omega_eps=oe,
        c1=parse(Float64, get(ENV, "AFT_C1_OVERRIDE", string(get(tr, "c1", 100.0)))))
end
# Differencing steps of the Jacobian (environment, so that every tool of the folder takes the same): the velocity step is
# STAGE20_RELU of the freestream speed (1e-7 since section 62 of the ledger, 1e-8 before), by STAGE20_USTEP: "speed" (the
# default since section 65: 1e-8 where the flow is slower than half the freestream speed), "uniform", or "local" (see fd_steps; it
# failed its test and is kept only as a record). STAGE20_OLD_CUT=1 restores the incomplete pattern at the trailing edge that
# every run before section 62 used (a diagnostic: it reproduces the old adjoints).
const USTEP = get(ENV, "STAGE20_USTEP", "speed")
const RELU_DEFAULT = parse(Float64, get(ENV, "STAGE20_RELU", "1e-7"))
const RELU_LOCAL_MAX = parse(Float64, get(ENV, "STAGE20_RELU_MAX", "1e-6"))
const OLD_CUT = get(ENV, "STAGE20_OLD_CUT", "0") == "1"
# STAGE20_JAC: "dual", the default since 1 Jan 2027, assembles the Jacobian (`jacobian`) and the load gradient (`load_gradient`) by numbers
# that carry their derivatives and the same colouring (exact_lin_dual.jl, included below): exact to round-off, no step, and about three
# times faster; the step settings above are then unused. "fd": central differences, which AFT jobs (7 unknowns) take in any case.
const JAC_MODE = get(ENV, "STAGE20_JAC", "dual")
JAC_MODE in ("fd", "dual") || error("STAGE20_JAC must be fd or dual, got \"$JAC_MODE\"")

"The linearisation workspace: the solver, the SST coefficient arrays, the job's conditions and settings."
mutable struct Lin
    s; c; cW; cE; cS; cN; cP; rhs; rk; rw; zero2; nodes; cellk; cellw; plans::Dict{Int,Any}
    cond::Dict{String,Any}; set::Dict{String,Any}
    vortex::Bool                    # Gamma is an unknown (true) or frozen (false)
    mach::Float64; alpha::Float64   # current freestream (may differ from the job's when a parameter is perturbed)
end
ncell(L::Lin) = L.s.NI * L.s.NJ
nunk(L::Lin) = nv(L) * ncell(L) + (L.vortex ? 1 : 0)

"Solver for a set of nodes with the job's settings (as drive_case.jl's job_solver); freestream Mach and incidence given."
# (alpha_flow_deg, 29 Nov 2026: the incidence reached by a fixed-lift march, drive_case.jl CL_TARGET; absent in every other job)
function make_solver(nd, cond, set; mach=cond["Mach"], alpha=get(cond, "alpha_flow_deg", cond["alpha_deg"]))
    T = Float64; ramp = cond["production_ramp_station"]
    tu = Float64(get(cond, "trip_upper", cond["trip"])); tl = Float64(get(cond, "trip_lower", cond["trip"]))   # (4 Dec 2026: per-surface trips)
    met = (tu > 0 || tl > 0) ?
        CMeshMetrics.build_metrics(nd.X, nd.Y, nd.NIW, nd.NIF; trip_upper=tu, trip_lower=tl, trip_side=:wall_order, scalar_type=T) :
        CMeshMetrics.build_metrics(nd.X, nd.Y, nd.NIW, nd.NIF; trip_upper=ramp, trip_lower=ramp, trip_side=:y_sign, scalar_type=T)
    cx, cy, cz, qw, _, _ = build_d3q39_static(T)
    s = M.build_sol_ka(KA.CPU(), met; drot=T(2), cxv=cx, cyv=cy, czv=cz, wv=qw, scalar_type=T)
    s.wall_flux = true; s.fullvisc = Int32(1)
    if set["limiter"] == "unlimited"
        M.set_airfoil_muscl_ka!(s, nd.X, nd.Y; limiter=:venkat); M.newton_unlimited_reconstruction!(s)
    else
        M.set_airfoil_muscl_ka!(s, nd.X, nd.Y; limiter=Symbol(set["limiter"]), smooth_coefficient=Float32(set["kappa"]))
    end
    set_conditions!(s, cond, set, mach, alpha)
    get(set, "turbulence", "sst") in ("sst", "sa") || error("exact_lin.jl: SST and SA jobs only")
    M.applyBC_ka!(s, Int32(2))
    s
end

"Freestream, viscosity and freestream turbulence for (mach, alpha) at the job's Reynolds number. Overwrites the fields."
function set_conditions!(s, cond, set, mach, alpha)
    M.set_freestream_ka!(s, Float64(mach), Float64(alpha)); s.nu_lam = hypot(s.uxi, s.uyi) / cond["Re"]
    if cond["viscosity"] == "sutherland"
        M.set_air_sutherland_ka!(s, cond["foil"] == "naca0012_tmr" ? 300.0 : 460 * 5 / 9)
    else
        M.set_air_constant_dynamic_ka!(s)
    end
    M.set_sst_ka!(s; tu_inf=set["tu_inf"], mu_t_ratio=set["mu_t_ratio"])
    # Spalart-Allmaras jobs (drive_case.jl TURB=sa): nu-tilde lives in s.tk, s.tom holds the constant w_inf (see is_sa)
    get(set, "turbulence", "sst") == "sa" && M.set_newton_sa!(s; nut_ratio=set["sa_ratio"], cb2=Symbol(set["sa_cb2"]),
        comp=Float64(get(set, "sa_comp", M.SA_COMP_C5)))     # the job's recorded constant; older jobs: the environment's (0 unless LUDWIG_SA_COMP)
    s
end

"""Load a finished drive_case.jl job: the solver on its mesh coarsened by `level` (1, 2 or 4), with the saved state
(restricted by averaging the level x level fine cells). `vortex`: treat the far-field vortex strength as an unknown."""
function load_job(dir; level::Int=1, vortex::Bool=true)
    sm = TOML.parsefile(joinpath(dir, "summary.toml")); cond = sm["conditions"]; set = sm["settings"]; flux_compare(M, set, dir)
    nodes = deserialize(joinpath(dir, "mesh_nodes.jls")); fs = deserialize(joinpath(dir, "final_state.jls"))
    nd = M.newton_coarsen_nodes(nodes, level)
    s = make_solver(nd, cond, set)
    tr = get(sm, "transition", nothing); register_aft!(s, nd, tr); tr === nothing || (set = merge(set, Dict("_aft" => tr)))
    L = Lin(s, M.newton_sst_init(s), ntuple(_ -> similar(s.dtf), 8)..., fill!(similar(s.dtf), 0), nd, zeros(s.NI, s.NJ), zeros(s.NI, s.NJ), Dict{Int,Any}(), cond, set, vortex,
        Float64(cond["Mach"]), Float64(get(cond, "alpha_flow_deg", cond["alpha_deg"])))
    # The stored state's own coarsening against mesh_nodes.jls: 1 for the standard jobs; a job run with LEVELS=4 alone stores
    # its final state on that level (20 Nov 2026, section 68).
    g = s.g; fsz = size(fs.fields["rho"], 1)
    fst = something(findfirst(k -> nodes.NI % k == 0 && fsz - nodes.NI ÷ k == 2g, 1:16), 1)
    level % fst == 0 || error("the job's state is stored on level 1/$fst; level 1/$level is finer")
    f = level ÷ fst; gf = (fsz - nodes.NI ÷ fst) ÷ 2
    aft = aft_on(L); q = zeros(nv(L), s.NI, s.NJ)
    for (v, name) in enumerate(aft ? ("rho", "ux", "uy", "T", "tk", "aft_n", "aft_g") : ("rho", "ux", "uy", "T", "tk", "tom"))
        A = fs.fields[name]; logmean = v == 5 || (v == 6 && !aft)
        for j in 1:s.NJ, i in 1:s.NI
            acc = 0.0
            for b in 1:f, a in 1:f
                x = Float64(A[gf+f*(i-1)+a, gf+f*(j-1)+b]); acc += logmean ? log(max(x, 1e-300)) : x
            end
            q[v, i, j] = logmean ? exp(acc / f^2) : acc / f^2
        end
    end
    s.gam = typeof(s.gam)(fs.gam_vortex)
    setq!(L, L.vortex ? vcat(vec(q), Float64(s.gam)) : vec(q))
    L
end

"Current unknowns as a vector."
function getq(L::Lin)
    s = L.s; g = s.g; ir = g+1:g+s.NI; jr = g+1:g+s.NJ
    q = Array{Float64}(undef, nv(L), s.NI, s.NJ)
    for (v, A) in enumerate(unknown_fields(L)); q[v, :, :] .= view(A, ir, jr); end
    L.vortex ? vcat(vec(q), Float64(s.gam)) : vec(q)
end

"Write the unknowns into the solver; ghost cells and the eddy viscosity follow in residual!."
function setq!(L::Lin, x)
    s = L.s; g = s.g; ir = g+1:g+s.NI; jr = g+1:g+s.NJ
    nvl = nv(L); q = reshape(view(x, 1:nvl*ncell(L)), nvl, s.NI, s.NJ)
    for (v, A) in enumerate(unknown_fields(L)); view(A, ir, jr) .= view(q, v, :, :); end
    L.vortex && (s.gam = typeof(s.gam)(x[end]))
    L
end

function sst_coeffs!(L::Lin)
    s = L.s; c = L.c
    M._k_newton_sst_coeffs!(s.backend)(c.akW, c.akE, c.akS, c.akN, c.awW, c.awE, c.awS, c.awN, c.dk, c.sk, c.dw, c.sw, c.sf2,
        s.tk, s.tom, s.nut, s.rho, s.T, s.ux, s.uy, s.xc, s.yc, s.Six, s.Siy, s.Sjx, s.Sjy, s.vol, s.wdist, s.gammat,
        s.nu_lam, s.rho_inf, s.suth, s.air_sutherland, Int32(s.NI), Int32(s.NJ), Int32(s.NIW), Int32(s.NIF), Int32(s.g),
        Int32(1); ndrange=(s.NI, s.NJ))
end

# The max of the SST eddy-viscosity limiter: the solver's own form when it has one (LUDWIG_SST_LIMITER_BAND), else max.
const LIMITER_MAX = isdefined(M, :_sst_limiter_max) ? M._sst_limiter_max : max
function _nut_loop!(nut, tk, tom, sf2, a1, g, NI, NJ, NIW, NIF)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            k = tk[i+g, j+g]; w = tom[i+g, j+g]
            wall = j <= 2 && NIW < i <= NIW + NIF
            nt = wall ? k / max(w, 1e-6) : a1 * k / LIMITER_MAX(a1 * w, Float64(sf2[i, j]))
            nut[i+g, j+g] = min(nt, 0.15)
        end
    end
end

"The algebraic eddy viscosity of the current k, omega and velocity field (the march's formula), ghosts included.
The flow boundary cells are refreshed first: the strain of the wall, cut and far-field rows reads them."
function eddy_viscosity!(L::Lin)
    s = L.s
    M.applyBC_ka!(s, Int32(2)); M._newton_sst_bc!(s)
    if is_sa(L)
        sa_coeffs!(L)                    # sf2 = the local laminar viscosity
        _sa_nut_loop!(s.nut, s.tk, L.c.sf2, s.g, s.NI, s.NJ)
    else
        sst_coeffs!(L)                   # sf2 = (strain or vorticity) x F2; it does not depend on nut
        _nut_loop!(s.nut, s.tk, s.tom, L.c.sf2, M.SST_A1_F64, s.g, s.NI, s.NJ, s.NIW, s.NIF)
    end
    M._newton_sst_bc!(s)
end

"A Spalart-Allmaras job: the fifth unknown is nu-tilde (in s.tk), its equation the march's SA system at infinite pseudo-time
step; the sixth unknown (s.tom, the constant w_inf of the march's storage) keeps the trivial equation tom - w_inf = 0, so
that the layout of six unknowns per cell and every tool of the folder stay as they are."
is_sa(L::Lin) = M.newton_sa_on(L.s)
sa_coeffs!(L::Lin) = M._newton_sa_coeffs!(L.s, L.c, M._NEWTON_SA[L.s].geo)
function _sa_nut_loop!(nut, tk, nuc, g, NI, NJ)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            n = Float64(tk[i+g, j+g]); nut[i+g, j+g] = min(n * M._sa_fv1(n / Float64(nuc[i, j])), 0.15)
        end
    end
end

function _pack_loop!(Rc, a1, a2, a3, a4, rk, rw, NI, NJ)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            Rc[1, i, j] = a1[i, j]; Rc[2, i, j] = a2[i, j]; Rc[3, i, j] = a3[i, j]; Rc[4, i, j] = a4[i, j]
            Rc[5, i, j] = -rk[i, j]; Rc[6, i, j] = -rw[i, j]        # the kernel returns b - A x
        end
    end
end

function _pack7_loop!(Rc, a1, a2, a3, a4, rk, rn, rg, NI, NJ)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            Rc[1, i, j] = a1[i, j]; Rc[2, i, j] = a2[i, j]; Rc[3, i, j] = a3[i, j]; Rc[4, i, j] = a4[i, j]
            Rc[5, i, j] = -rk[i, j]; Rc[6, i, j] = -rn[i, j]; Rc[7, i, j] = -rg[i, j]   # the kernel returns b - A x
        end
    end
end

"The residual of the steady system at the solver's current unknowns, written into R (length nunk)."
function residual!(R, L::Lin)
    s = L.s; NI, NJ = s.NI, s.NJ; bk = s.backend
    eddy_viscosity!(L)
    M._raw_residual_ka!(s, Int32(2), Int32(1))
    sa = is_sa(L); sa ? sa_coeffs!(L) : sst_coeffs!(L)
    c = L.c; ni, nj, niw, nif, g = Int32(NI), Int32(NJ), Int32(s.NIW), Int32(s.NIF), Int32(s.g)
    system!(aW, aE, aS, aN, D, S, phi, far, isk) = M._k_newton_sst_system!(bk)(L.cW, L.cE, L.cS, L.cN, L.cP, L.rhs, aW, aE, aS, aN, D, S,
        phi, L.zero2, s.rho, s.T, s.wdist, eltype(L.cP)(far), Int32(isk), s.nu_lam, s.rho_inf, s.suth, s.air_sutherland, ni, nj, niw, nif, g;
        ndrange=(NI, NJ))
    ir = s.g+1:s.g+NI; jr = s.g+1:s.g+NJ
    copyto!(L.cellk, view(s.tk, ir, jr)); copyto!(L.cellw, view(s.tom, ir, jr))
    system!(c.akW, c.akE, c.akS, c.akN, c.dk, c.sk, s.tk, s.k_inf, 1)
    M._k_newton_scalar_residual!(bk)(L.rk, L.rhs, L.cellk, L.cW, L.cE, L.cS, L.cN, L.cP, ni, nj, niw, nif; ndrange=(NI, NJ))
    if aft_on(L)
        # the AFT rows (3 Dec 2026): n and g, each the march's scalar system at infinite pseudo-time step, with the zero-gradient
        # wall (isk = 2) and the free-stream value 0; SA's ft2 already took g in sa_coeffs!
        st = M._NEWTON_AFT[s]; geo = M._NEWTON_SA[s].geo; w = aftwork(L)
        for (which, f, rr, cell) in ((1, st.n, w.rn, w.cn), (2, st.g, w.rg, w.cg))
            M._newton_aft_coeffs!(s, st, geo, which)
            system!(st.aW, st.aE, st.aS, st.aN, st.dg, st.src, f, 0.0, 2)
            copyto!(cell, view(f, ir, jr))
            M._k_newton_scalar_residual!(bk)(rr, L.rhs, cell, L.cW, L.cE, L.cS, L.cN, L.cP, ni, nj, niw, nif; ndrange=(NI, NJ))
        end
        _pack7_loop!(reshape(view(R, 1:7*NI*NJ), 7, NI, NJ), s.dc_r, s.dc_mx, s.dc_my, s.dc_e, L.rk, w.rn, w.rg, NI, NJ)
    else
        if sa
            L.rw .= Float64(s.w_inf) .- L.cellw                     # the trivial sixth equation, in the kernel's sign (b - A x)
        else
            system!(c.awW, c.awE, c.awS, c.awN, c.dw, c.sw, s.tom, s.w_inf, 0)
            M._k_newton_scalar_residual!(bk)(L.rw, L.rhs, L.cellw, L.cW, L.cE, L.cS, L.cN, L.cP, ni, nj, niw, nif; ndrange=(NI, NJ))
        end
        _pack_loop!(reshape(view(R, 1:NV*NI*NJ), NV, NI, NJ), s.dc_r, s.dc_mx, s.dc_my, s.dc_e, L.rk, L.rw, NI, NJ)
    end
    if L.vortex
        cl, _ = M.loads_ka(s)
        R[end] = Float64(s.gam) - 0.5 * hypot(Float64(s.uxi), Float64(s.uyi)) * Float64(cl)
    end
    R
end
residual(L::Lin, x) = (setq!(L, x); residual!(zeros(nunk(L)), L))
loads(L::Lin, x) = (setq!(L, x); Float64.(M.loads_ka(L.s)))

function _norm_loop(Rc, vol, k, NI, NJ, byvol)
    acc = 0.0
    @inbounds for j in 1:NJ, i in 1:NI; acc += abs2(byvol ? Rc[k, i, j] / vol[i, j] : Rc[k, i, j]); end
    acc
end
"Root-mean-square magnitudes of the six residuals (the public diagnostics' scaling for the flow; unscaled SST rows)."
function residual_norms(L::Lin, R)
    s = L.s; NI, NJ = s.NI, s.NJ; n = NI * NJ
    r = max(Float64(s.rho_inf), 1e-12); u = max(hypot(Float64(s.uxi), Float64(s.uyi)), 1e-3); e = max(Float64(s.eint * s.T_inf), u * u)
    nvl = nv(L); sc = (r, r * u, r * u, r * e); Rc = reshape(view(R, 1:nvl*n), nvl, NI, NJ)
    fl = ntuple(k -> sqrt(_norm_loop(Rc, s.vol, k, NI, NJ, true) / n) / sc[k], 4)
    nvl == 7 && return (fl..., sqrt(_norm_loop(Rc, s.vol, 5, NI, NJ, false) / n), sqrt(_norm_loop(Rc, s.vol, 6, NI, NJ, false) / n),
                        sqrt(_norm_loop(Rc, s.vol, 7, NI, NJ, false) / n))
    (fl..., sqrt(_norm_loop(Rc, s.vol, 5, NI, NJ, false) / n), sqrt(_norm_loop(Rc, s.vol, 6, NI, NJ, false) / n))
end

"""Gradient of (C_L, C_D) with respect to the unknowns: two vectors of length nunk. The loads read the first row of wall
cells only, each face its own cell, so every wall cell is differenced on its own (central, relative step `rel`)."""
function load_gradient(L::Lin, x; rel=1e-6)
    JAC_MODE == "dual" && !aft_on(L) && return load_gradient_dual(L, x)            # (exact, exact_lin_dual.jl)
    s = L.s; g = s.g; N = nunk(L); setq!(L, x)
    gl = zeros(N); gd = zeros(N); u = max(hypot(Float64(s.uxi), Float64(s.uyi)), 1e-3); nvl = nv(L)
    idx(v, i, j) = v + nvl * ((i - 1) + s.NI * (j - 1))
    for (v, A) in enumerate((s.rho, s.ux, s.uy, s.T)), i in s.NIW+1:s.NIW+s.NIF
        a0 = A[i+g, 1+g]; h = v in (2, 3) ? rel * u : rel * abs(a0)
        A[i+g, 1+g] = a0 + h; lp, dp = M.loads_ka(s); A[i+g, 1+g] = a0 - h; lm, dm = M.loads_ka(s); A[i+g, 1+g] = a0
        gl[idx(v, i, 1)] = (Float64(lp) - Float64(lm)) / (2h); gd[idx(v, i, 1)] = (Float64(dp) - Float64(dm)) / (2h)
    end
    gl, gd
end

# ---- colouring --------------------------------------------------------------------------------------------------------
# Block colouring with period B = 2r+1 in both index directions. The first r rows of the lower wake, and of the 3r foil
# columns beside it, get their own colours, because the wake cut makes them neighbours of the upper-side cells of the same
# rows (mirror i -> NI+1-i), and through the corner of the cut at the trailing edge a wake cell also reaches the first-row
# foil cells of the other surface (found 20 Nov 2026: the pair was missing, ledger section 62). The check in `colour_plan`
# verifies that no equation is claimed twice within a colour.
function colouring(L::Lin, r::Int)
    s = L.s; NI, NJ, NIW = s.NI, s.NJ, s.NIW; B = 2r + 1
    col = Matrix{Int}(undef, NI, NJ)
    for j in 1:NJ, i in 1:NI
        col[i, j] = (i <= NIW + 3r && j <= r) ? B * B + (i % B) + B * (j - 1) + 1 : (i % B) + B * (j % B) + 1
    end
    col, B * B + B * r
end

"Cells (linear index i + NI (j-1)) whose equations can depend on cell (i,j) within radius r: the direct box and, across the wake cut, its mirror (wake and foil cells: the foil cells beside the trailing edge see the wake cells of the other side through the corner)."
function affected(NI, NJ, NIW, NIF, i, j, r)
    out = Int32[]
    for jj in max(1, j - r):min(NJ, j + r), ii in max(1, i - r):min(NI, i + r); push!(out, ii + NI * (jj - 1)); end
    if j <= r && (i <= NIW + r || i > NIW + NIF - r)          # near the cut (wake cells and the foil cells beside the trailing edge)
        im = NI + 1 - i
        for jj in 1:(r + 1 - j), ii in max(1, im - r):min(NI, im + r)
            (OLD_CUT && !(ii <= NIW || ii > NIW + NIF)) || push!(out, ii + NI * (jj - 1))
        end
    end
    unique!(sort!(out))
end

"The cells of each colour and their affected-cell lists, checked for conflicts; cached per radius."
function colour_plan(L::Lin, r::Int)
    haskey(L.plans, r) && return L.plans[r]
    s = L.s; NI, NJ = s.NI, s.NJ; col, ncol = colouring(L, r)
    cells = [Int32[] for _ in 1:ncol]; aff = Vector{Vector{Int32}}(undef, NI * NJ)
    for j in 1:NJ, i in 1:NI
        push!(cells[col[i, j]], i + NI * (j - 1)); aff[i+NI*(j-1)] = affected(NI, NJ, s.NIW, s.NIF, i, j, r)
    end
    owner = zeros(Int32, NI * NJ)
    for c in 1:ncol
        fill!(owner, 0)
        for p in cells[c], q in aff[p]
            owner[q] == 0 || error("colouring conflict at cell $q, colour $c")
            owner[q] = p
        end
    end
    L.plans[r] = (; cells, aff, ncol)
end

function _extract!(I, Jc, V, Rp, Rm, cells, aff, h, v, nvl=NV)
    @inbounds for p in cells
        jc = v + nvl * (p - 1); hh = 2 * h[jc]
        for q in aff[p], e in 1:nvl
            row = e + nvl * (q - 1); d = Rp[row] - Rm[row]
            d == 0 || (push!(I, row); push!(Jc, jc); push!(V, d / hh))
        end
    end
end

"""The Jacobian dG/dq at x as a sparse matrix, by central differences with the block colouring of radius `r`.
The row of the vortex equation comes from the per-cell load gradient; its column is differenced on its own."""
function jacobian(L::Lin, x; r::Int=2, rel=1e-6, relu=RELU_DEFAULT, verbose::Bool=true)
    JAC_MODE == "dual" && !aft_on(L) && return jacobian_dual(L, x; r, verbose)     # (exact, exact_lin_dual.jl)
    s = L.s; n = ncell(L); N = nunk(L); t0 = time()
    plan = colour_plan(L, r); h = vec(fd_steps(L, x; rel, relu))
    I = Int[]; Jc = Int[]; V = Float64[]
    sizehint!(I, 50 * N); sizehint!(Jc, 50 * N); sizehint!(V, 50 * N)
    xp = copy(x); Rp = zeros(N); Rm = zeros(N); nres = 0; nvl = nv(L)
    for c in 1:plan.ncol
        cells = plan.cells[c]; isempty(cells) && continue
        for v in 1:nvl
            @inbounds for p in cells; k = v + nvl * (p - 1); xp[k] = x[k] + h[k]; end
            setq!(L, xp); residual!(Rp, L)
            @inbounds for p in cells; k = v + nvl * (p - 1); xp[k] = x[k] - h[k]; end
            setq!(L, xp); residual!(Rm, L); nres += 2
            @inbounds for p in cells; k = v + nvl * (p - 1); xp[k] = x[k]; end
            _extract!(I, Jc, V, Rp, Rm, cells, plan.aff, h, v, nvl)
        end
        verbose && c % 10 == 0 && (@printf("  colour %d/%d, %.0f s\n", c, plan.ncol, time() - t0); flush(stdout))
    end
    if L.vortex
        hg = rel * max(abs(x[N]), 1e-3 * hypot(Float64(s.uxi), Float64(s.uyi)))
        xp[N] = x[N] + hg; setq!(L, xp); residual!(Rp, L); xp[N] = x[N] - hg; setq!(L, xp); residual!(Rm, L); xp[N] = x[N]; nres += 2
        for row in 1:N-1          # the column of Gamma: the far-field boundary cells (dense in principle)
            d = Rp[row] - Rm[row]; d == 0 || (push!(I, row); push!(Jc, N); push!(V, d / (2hg)))
        end
        push!(I, N); push!(Jc, N); push!(V, 1.0)
        gl, _ = load_gradient(L, x; rel); f = -0.5 * hypot(Float64(s.uxi), Float64(s.uyi))
        for k in 1:N-1; gl[k] == 0 || (push!(I, N); push!(Jc, k); push!(V, f * gl[k])); end
    end
    setq!(L, x)
    J = sparse(I, Jc, V, N, N)
    verbose && @printf("Jacobian: %d unknowns, %d nonzeros (%.1f per row), %d colours, %d residual evaluations, %.0f s\n",
        N, nnz(J), nnz(J) / N, plan.ncol, nres, time() - t0)
    J, (; ncol=plan.ncol, nres, seconds=time() - t0)
end


"Directional derivative of the residual by central differences (the reference for check J-1)."
function fd_directional(L::Lin, x, v; rel=1e-9)
    h = rel / maximum(abs, v ./ scale_vector(L, x))
    Rp = residual(L, x .+ h .* v); Rm = residual(L, x .- h .* v); setq!(L, x)
    (Rp .- Rm) ./ (2h)
end

"Typical magnitude of each unknown (for random test vectors and for scaling)."
function scale_vector(L::Lin, x)
    h = vec(fd_steps(L, x; rel=1.0, relu=1.0)); L.vortex ? vcat(h, max(abs(x[end]), 1e-3 * hypot(Float64(L.s.uxi), Float64(L.s.uyi)))) : h
end

"The pseudo-time mass matrix: V dU/dq for the flow rows (4x4 blocks), identity for the SST rows, zero for Gamma."
function mass_matrix(L::Lin, x)
    s = L.s; NI, NJ = s.NI, s.NJ; n = ncell(L); N = nunk(L); e = Float64(s.eint)
    nvl = nv(L); q = reshape(view(x, 1:nvl*n), nvl, NI, NJ); I = Int[]; Jc = Int[]; V = Float64[]
    idx(v, i, j) = v + nvl * ((i - 1) + NI * (j - 1))
    for j in 1:NJ, i in 1:NI
        vol = Float64(s.vol[i, j]); r, u, w, T = q[1, i, j], q[2, i, j], q[3, i, j], q[4, i, j]
        B = [1.0 0 0 0; u r 0 0; w 0 r 0; (e*T+(u*u+w*w)/2) r*u r*w r*e]
        for a in 1:4, b in 1:4
            B[a, b] == 0 || (push!(I, idx(a, i, j)); push!(Jc, idx(b, i, j)); push!(V, vol * B[a, b]))
        end
        for a in 5:nvl; push!(I, idx(a, i, j)); push!(Jc, idx(a, i, j)); push!(V, 1.0); end
    end
    sparse(I, Jc, V, N, N)
end

"""Direct Newton iteration with pseudo-transient continuation: (Mass/dtau + J) dq = -G, exact Jacobian rebuilt every step,
sparse LU. `cfl`: pseudo-time CFL of the first step (Inf: pure Newton throughout).
- Convergence: the largest of the four flow residual norms over `ref` (the cold values) below `tol`; all six are printed.
- Step acceptance is scale-free (the natural monotonicity test): with the factorisation of this step, the next correction
  dq2 = -A^-1 G(x + a dq) must be smaller than the current one, |dq2| < (1 - a/4) |dq|, in the norm scaled by the local
  magnitude of each unknown. The step length a = 1, 1/2, ... (at most `halvings`) is the first that passes and gives a
  physical state. A residual-based test fails here: the SST residuals have corners (first-order upwind switches; at zero
  incidence the whole wake cut sits on one), and their cold reference values are tiny.
- After an accepted step the CFL follows the flow residual (switched evolution relaxation): multiplied by old/new, limited
  to [1/2, growth], and by the step length. After a rejected step: pure Newton first takes the full step regardless (at most
  twice in a row; it leaves a corner), then falls back to `cfl_fallback`; a pseudo-time step divides the CFL by 10. The
  iteration stops below `cflmin`.
- `best=true` (opt-in, 28 Nov 2026; default false, unchanged): the iterate with the smallest largest-of-six residual over `ref`
  (the rows with ref > 0) among those AFTER the first step, the last included, is returned instead of the last one. Reason: on
  the full 197k level of the stage-22 trims the iteration cycled near 1e-6 to 1e-5 of cold, and where it stopped after its last
  step was chance (k8r_m0150: 6.5e-7, 2.7e-6, 1.4e-5 after 13 steps each). The start is not ranked: a state moved to a new
  incidence reads 2e-7 of cold, its change being in the far-field cells only, and ranking it let an unconverged start win
  (t9_chordtest2).
Returns (x, history, ref)."""
function direct_newton!(L::Lin, x; steps=20, tol=1e-12, cfl=Inf, growth=10.0, cflmax=Inf, cfl_fallback=1e3, cflmin=0.1, r=2,
        ref=nothing, halvings=5, verbose=true, tol6=Inf, best=false, ntclip=false)
    s = L.s; N = nunk(L); hist = NamedTuple[]; t0 = time()
    R = residual(L, x); ref = ref === nothing ? collect(residual_norms(L, R)) : ref
    merit(R) = maximum(collect(residual_norms(L, R))[1:4] ./ ref[1:4])
    worst6(R) = (v = collect(residual_norms(L, R)) ./ ref; maximum(v[k] for k in eachindex(v) if ref[k] > 0; init=0.0))
    wbest = Inf; xbest = best ? copy(x) : x
    nvl = nv(L)                                                        # (AFT: n and g carry no sign condition)
    physical(y) = (q = reshape(view(y, 1:nvl*ncell(L)), nvl, s.NI, s.NJ); all(isfinite, y) && minimum(view(q, 1, :, :)) > 1e-3 &&
        minimum(view(q, 4, :, :)) > 1e-3 && minimum(view(q, 5, :, :)) > 0 && (nvl == 7 || minimum(view(q, 6, :, :)) > 0))
    # (3 Dec 2026; AFT jobs only, nvl == 7: SA and SST jobs unchanged) n and g are projected onto the AFT march step's bounds
    # (n in [0, _AFT_NMAX], g in [_AFT_GMIN, 0]) after every update, and the step test and the CFL follow ALL rows (worst over ref),
    # not the four flow rows alone: without both, steps accepted on the flow rows sent g positive and the nt, n, g rows to 1e14
    # (transition_aft/newton_finish.jl from aft_rref49_a00, development notes section 119).
    aftp = nvl == 7
    # ntclip=true (4 Dec 2026, opt-in; SA jobs only; default false: unchanged): nt is floored at 1e-8 nu after every update and the
    # step test and the CFL follow all rows. Why: when the trips move (optimiser key trans=en) only the nt row is disturbed; the Newton
    # step drives nt negative in the laminar region (nt ~ 0.03 nu there; 349 cells for 0.02 c of trip movement, ten_a04), the
    # positivity test refuses every step length, and the pseudo-time fallback judged on the four converged flow rows never moves nt
    # (transition_en/en_newton_probe.jl). The SA source already reads max(nt, 0).
    ntc = ntclip && nvl == 6 && is_sa(L); ntmin = 1e-8 * Float64(s.nu_lam)
    project!(y) = (if aftp
        q = reshape(view(y, 1:nvl*ncell(L)), nvl, s.NI, s.NJ)
        q[6, :, :] .= clamp.(q[6, :, :], 0.0, M._AFT_NMAX); q[7, :, :] .= clamp.(q[7, :, :], M._AFT_GMIN, 0.0)
    elseif ntc
        q = reshape(view(y, 1:nvl*ncell(L)), nvl, s.NI, s.NJ); q[5, :, :] .= max.(q[5, :, :], ntmin)
    end; y)
    meritA(R) = (aftp || ntc) ? worst6(R) : merit(R)
    lukeep = Ref{Any}(nothing); d0 = similar(s.dtf); dvec = zeros(N); J = nothing; fresh = false; forced = 0
    for it in 1:steps
        m0 = merit(R); mA0 = meritA(R); six = collect(residual_norms(L, R)) ./ ref
        best && it > 1 && (w6b = worst6(R); w6b < wbest && (wbest = w6b; xbest .= x))   # best=true: the smallest residual visited after the first step
        cl, cd = loads(L, x)
        push!(hist, (; it=it - 1, six, cl, cd, cfl, seconds=time() - t0))
        verbose && (@printf("newton %3d  cfl %8.2g  six/ref %s  CL %.8f CD %.9f  %5.0f s\n", it - 1, cfl, string(round.(six; sigdigits=3)), cl, cd, time() - t0); flush(stdout))
        # tol6 (21 Nov 2026): the stop also asks every one of the six residuals to be below tol6. Without it a start that
        # differs from a converged state only in the turbulence equations stops at step 0 (ledger sections 94 and 98).
        m0 < tol && maximum(six[k] for k in eachindex(six) if ref[k] > 0; init=0.0) < tol6 && break
        fresh || ((J, _) = jacobian(L, x; r, verbose=false))
        fresh = false
        A = J
        if isfinite(cfl)
            setq!(L, x); M.newton_d0!(d0, s, cfl)                    # d0 = V/dtau per cell
            for j in 1:s.NJ, i in 1:s.NI, v in 1:nvl
                dvec[v+nvl*((i-1)+s.NI*(j-1))] = Float64(d0[i, j]) / Float64(s.vol[i, j])
            end
            L.vortex && (dvec[N] = 0.0)
            A = J + spdiagm(0 => dvec) * mass_matrix(L, x)
        end
        Alu = direct_lu(A; keep=lukeep); dq = -(Alu \ R)
        sc = scale_vector(L, x); snorm(v) = sqrt(sum(abs2, v ./ sc) / N); nd = snorm(dq)
        a = 1.0; ok = false; Rn = R; nd2 = Inf
        for _ in 0:halvings
            y = project!(x .+ a .* dq)
            if physical(y)
                Rn = residual(L, y)
                if all(isfinite, Rn)
                    # Pure Newton: the natural test. A pseudo-time step: the flow residual may not more than double (a small
                    # pseudo-time step cannot shrink the next correction by a quarter, so the natural test would reject them all).
                    nd2 = snorm(Alu \ Rn)
                    if isfinite(cfl) ? meritA(Rn) < 2 * mA0 : nd2 < (1 - a / 4) * nd
                        x .= y; ok = true; break
                    end
                end
            end
            a /= 2
        end
        if ok
            R = Rn; m1 = merit(R); mA1 = meritA(R); a == 1.0 && (forced = 0)
            isfinite(cfl) && (cfl = min(cflmax, cfl * clamp(mA0 / mA1, 0.5, growth) * a))
            verbose && @printf("  step %.3g, correction %.2e -> %.2e (scaled)\n", a, nd, nd2)
        elseif !isfinite(cfl) && forced < 2 && physical(project!(x .+ dq))
            x .+= dq; project!(x); R = residual(L, x); forced += 1
            verbose && @printf("  no step length shrinks the next correction (%.2e); full step taken (%d)\n", nd, forced)
        else
            cfl = isfinite(cfl) ? cfl / 10 : cfl_fallback
            fresh = true                                             # the Jacobian at x is still valid
            verbose && @printf("  step rejected; pseudo-time CFL now %.3g\n", cfl)
            setq!(L, x)
            cfl < cflmin && (verbose && println("  CFL below its minimum; stopping"); break)
        end
    end
    best && (worst6(R) <= wbest || (x .= xbest))                              # best=true: the last iterate only if no earlier one was better
    setq!(L, x)
    x, hist, ref
end

"Residual norms of the cold start of this mesh, flux and freestream (uniform fields after the first SST sweep, as drive_case.jl): the reference of 'over cold'."
function cold_reference(L::Lin)
    x = getq(L); s = L.s
    set_conditions!(s, L.cond, L.set, L.mach, L.alpha); M.applyBC_ka!(s, Int32(2)); M.prepare_dt_ka!(s, 0.45f0)
    is_sa(L) || M.sst_step_ka!(s; corrected_wall_metric=true)
    L.vortex || (s.gam = zero(s.gam))
    aft_on(L) && (fill!(M._NEWTON_AFT[s].n, 0); fill!(M._NEWTON_AFT[s].g, 0))   # AFT: the free stream's n = g = 0
    y = getq(L); L.vortex && (y[end] = 0.0)
    r = collect(residual_norms(L, residual(L, y)))
    is_sa(L) && (r[6] = 1.0)             # the trivial sixth equation has no cold residual
    aft_on(L) && (r[6] = 1.0; r[7] = 1.0)   # AFT: n and g have no cold residual either (a uniform free stream has no vorticity)
    setq!(L, x); r
end

"""Finite-difference steps per unknown: relative `rel` of a local magnitude; `relu` for the velocities, relative to the
freestream speed. The velocity step is smaller because the SST advection is first-order upwind: where the wall-normal
velocity is below the step (it is 1e-7 to 1e-6 of the freestream speed in the wall rows) a central difference straddles the
upwind switch (check J-1, ledger section 59)."""
function fd_steps(L::Lin, x; rel=1e-6, relu=RELU_DEFAULT, umode=USTEP)
    s = L.s; n = ncell(L); nvl = nv(L); q = reshape(view(x, 1:nvl*n), nvl, s.NI, s.NJ); h = similar(q)
    u = max(hypot(Float64(s.uxi), Float64(s.uyi)), 1e-3)
    @inbounds for j in 1:s.NJ, i in 1:s.NI
        hu = relu * u
        if umode == "local"
            # The switches of the discretisation act on the velocity components normal to the cell's faces (the upwind
            # direction of the SST advection): the step stays a hundredth of the smaller one, between 1e-9 and RELU_LOCAL_MAX
            # of the freestream speed. Away from the wall this is 100 times the uniform step, i.e. 100 times less round-off.
            ax = 0.5 * (Float64(s.Six[i, j]) + Float64(s.Six[i+1, j])); ay = 0.5 * (Float64(s.Siy[i, j]) + Float64(s.Siy[i+1, j]))
            bx = 0.5 * (Float64(s.Sjx[i, j]) + Float64(s.Sjx[i, j+1])); by = 0.5 * (Float64(s.Sjy[i, j]) + Float64(s.Sjy[i, j+1]))
            ui = abs(q[2, i, j] * ax + q[3, i, j] * ay) / max(hypot(ax, ay), 1e-300)
            uj = abs(q[2, i, j] * bx + q[3, i, j] * by) / max(hypot(bx, by), 1e-300)
            hu = clamp(0.01 * min(ui, uj), 1e-9 * u, RELU_LOCAL_MAX * u)
        end
        # "speed": the small step only where the flow is slow (the wall rows, where the wall-normal velocity is 1e-7 to 1e-6 of the
        # freestream speed and a larger step straddles the upwind switch of the turbulence equations); elsewhere relu, whose
        # round-off in the large outer cells is ten times smaller.
        umode == "speed" && hypot(q[2, i, j], q[3, i, j]) < 0.5 * u && (hu = min(hu, 1e-8 * u))
        h[1, i, j] = rel * q[1, i, j]; h[2, i, j] = hu; h[3, i, j] = hu; h[4, i, j] = rel * q[4, i, j]
        # k is many orders below its freestream value next to the wall: the step must stay relative to the local k
        h[5, i, j] = rel * max(q[5, i, j], 1e-300)
        if nvl == 7                                  # AFT: n (0 in the free stream, up to about 2 Ncrit) and g (0 to -4): steps of order rel
            h[6, i, j] = rel * max(abs(q[6, i, j]), 1.0); h[7, i, j] = rel * max(abs(q[7, i, j]), 1.0)
        else
            h[6, i, j] = rel * q[6, i, j]
        end
    end
    h
end

"A workspace like L on other nodes (a displaced mesh of the same topology), at L's current freestream; its fields are freestream until setq!."
function lin_on_nodes(L::Lin, nd)
    s = make_solver(nd, L.cond, L.set; mach=L.mach, alpha=L.alpha)
    register_aft!(s, nd, get(L.set, "_aft", nothing))            # AFT (3 Dec 2026): the new solver carries the model too
    Lin(s, M.newton_sst_init(s), ntuple(_ -> similar(s.dtf), 8)..., fill!(similar(s.dtf), 0), nd, zeros(s.NI, s.NJ), zeros(s.NI, s.NJ),
        Dict{Int,Any}(), L.cond, L.set, L.vortex, L.mach, L.alpha)
end

"""Lift and drag coefficient carried by each wall face (the arithmetic of loads_ka for the no-slip gas wall with the full
viscous stress), at the solver's current fields. Their sums are loads_ka's values; `face_loads` checks that."""
function face_loads(L::Lin)
    s = L.s; g = s.g; n = s.NIF; cs2 = Float64(M._gas_cs2(eltype(s.rho)))
    (s.cav == Int32(0) && s.fullvisc == Int32(1) && s.wallfun == 0 && s.nu_lam > 0) || error("face_loads: resolved no-slip gas wall only")
    cl = zeros(n); cd = zeros(n); q = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2); ca = Float64(s.ca); sa = Float64(s.sa)
    for (k, i) in enumerate(s.NIW+1:s.NIW+s.NIF)
        r = Float64(s.rho[i+g, g+1]); T = s.T[i+g, g+1]; u = Float64(s.ux[i+g, g+1]); v = Float64(s.uy[i+g, g+1])
        sx = Float64(s.Sjx1_h[i]); sy = Float64(s.Sjy1_h[i]); Sf = sqrt(sx^2 + sy^2); d1 = 0.5 * Float64(s.vol1_h[i]) / Sf + 1e-30
        pw = r * cs2 * Float64(T); fx = -pw * sx; fy = -pw * sy
        muw = s.air_sutherland != Int32(0) ? Float64(s.rho_inf) * Float64(s.nu_lam) * Float64(M._mufac(T, s.suth)) * Sf / d1 :
              r * Float64(s.nu_lam) * Sf / d1 * Float64(M._mufac(T, s.suth))
        tx, ty = M._wall_stokes_traction(u, v, sx / Sf, sy / Sf, muw); fx += tx; fy += ty
        cl[k] = (fy * ca - fx * sa) / q; cd[k] = (fx * ca + fy * sa) / q
    end
    tl, td = Float64.(M.loads_ka(s))
    (abs(sum(cl) - tl) <= 1e-9 * max(abs(tl), 1e-3) && abs(sum(cd) - td) <= 1e-9 * max(abs(td), 1e-3)) ||
        error("face_loads does not reproduce loads_ka: $(sum(cl)) $(sum(cd)) against $tl $td")
    cl, cd
end

# The exact route (STAGE20_JAC): jacobian_dual, load_gradient_dual, dual_directional.
JAC_MODE == "dual" && include(joinpath(@__DIR__, "exact_lin_dual.jl"))
