# ONERA OAT15A transonic buffet (Jacquin et al. 2009: M 0.73, Re 3e6, trips at x/c 0.07; buffet near 70 Hz at 3.5 deg) on
# the marched C+H mesh of its blunt trailing edge (0.5 % c), with BDF2 dual time on the two-block Newton march
# (src/compressible/cmesh_unsteady_newton_pair_ka.jl). Stage U4 of the unsteady plan (18 Nov 2026). CPU, Float64.
# Start: a steady cold run with mesh sequencing (newton_pair_cold_run); then the physical-time march from its state, the
# far-field vortex held at its steady value. Optional kick: the velocity field of the steady start rotated by KICK deg (a
# smooth disturbance on the body; the inflow is unchanged). A change of the far-field incidence alone reaches the body only
# after acoustic times (18 Nov smoke run: a 1-deg inflow change for 0.6 c/U only rotated the force axes).
#   julia --startup-file=no --threads=16 --project=src drive_oat15a.jl
# Environment (JOB_*): ALPHA (3.5), MACH (0.73), RE (3e6), NFOIL (768), NWAKE (192), NNORMAL (128), TE_DS (1e-3),
#   WAKE_ASPECT (200), LEVELS (4,2,1), NSTEPS (200,200,300) steady steps per level, DT (time step in c/U, 0.1), TEND (end
#   time in c/U, 150), INNER_MAX (20), INNER_TOL (1e-3), CFL_INNER (1e4), CFL_ADAPT (0; 1 = inner CFL control), KICK (0 deg), EVERY_WALL (5 steps
#   between wall-pressure samples), EVERY_CHECKPOINT (200), TSTAT (start of the statistics window in c/U; default the last
#   half), RESTART (path of a restart file; skips the steady start), TAG.
#   FRAMES (0; n > 0: every n steps the Mach number of both blocks is appended to frames.bin, for flow-field videos:
#   rows of Float64 t in c/U, then Float32 Mach of the C block (NI x NJ) and of the strip block; 22 Nov 2026).
#   Flux and SST from the environment (LUDWIG_KINETIC_FLUX, LUDWIG_KINETIC_SHEAR_FLOOR, LUDWIG_SST_VARIANT); unset, the flux is the app's (../flux_default.jl).
#   TURB (sst; or sa: the Spalart-Allmaras model of the Newton march, set_newton_sa!, free-stream nu-tilde 3 nu; 19 Nov 2026).
const JOB_START = parse(Float64, get(ENV, "JOB_START_EPOCH", string(time())))
using Dates, Printf, Serialization, LinearAlgebra, Statistics, TOML
using KernelAbstractions, StaticArrays
const LBM_F = Float32
const HERE = @__DIR__
const REPO = normpath(joinpath(HERE, "..", "..", ".."))
env(k, d) = get(ENV, "JOB_" * k, d)
num(k, d) = parse(Float64, env(k, string(d)))
ints(k, d) = Tuple(parse.(Int, split(env(k, d), ',')))
const ALPHA = num("ALPHA", 3.5); const MACH = num("MACH", 0.73); const RE = num("RE", 3e6)
const TRIP = 0.07; const TEMP = 271.0; const CHORD_M = 0.23
const NFOIL = parse(Int, env("NFOIL", "768")); const NWAKE = parse(Int, env("NWAKE", "192")); const NNORMAL = parse(Int, env("NNORMAL", "128"))
const TE_DS = num("TE_DS", 1e-3); const WAKE_ASPECT = num("WAKE_ASPECT", 200.0)
const LEVELS = ints("LEVELS", "4,2,1"); const NSTEPS = ints("NSTEPS", "200,200,300")
const DT = num("DT", 0.1); const TEND = num("TEND", 150.0)
const INNER_MAX = parse(Int, env("INNER_MAX", "20")); const INNER_TOL = num("INNER_TOL", 1e-3); const CFL_INNER = num("CFL_INNER", 1e4)
const CFL_ADAPT = env("CFL_ADAPT", "0") == "1"      # inner CFL control of the dual time step (cfl_adapt; 19 Nov 2026, RESULTS section 41)
const KICK = num("KICK", 0.0)
const EVERY_WALL = parse(Int, env("EVERY_WALL", "5")); const EVERY_CHECKPOINT = parse(Int, env("EVERY_CHECKPOINT", "200"))
const TSTAT = num("TSTAT", NaN)
const FRAMES = parse(Int, env("FRAMES", "0"))            # steps between flow-field frames (0: none)
const TURB = env("TURB", "sst"); TURB in ("sst", "sa") || error("TURB must be sst or sa")
# SA_COMP (22 Nov 2026): the SA compressibility correction's constant; unset: the solver's rule for drivers (3.5 from Mach 0.6 up)
const SA_COMP_KEY = env("SA_COMP", "")
const TAG = env("TAG", "oat15a_" * Dates.format(now(UTC), "yyyymmdd_HHMMSS"))
const OUT = joinpath(HERE, "results", TAG); mkpath(OUT)
include(joinpath(HERE, "..", "flux_default.jl")); flux_default!(length(LEVELS))      # the app's face flux unless LUDWIG_KINETIC_FLUX names one
include(joinpath(REPO, "src", "collision", "lattice.jl"))
include(joinpath(REPO, "src", "cmesh", "cmesh_gen.jl"))
include(joinpath(REPO, "src", "cmesh", "cmesh_metrics.jl"))
include(joinpath(REPO, "src", "compressible", "cmesh_solver_ka.jl"))
const M = CMeshSolverKA
const KA = KernelAbstractions
const SA_COMP = TURB == "sa" ? (isempty(SA_COMP_KEY) ? M.newton_sa_comp_default(MACH) : parse(Float64, SA_COMP_KEY)) : 0.0
# Geometry: the web app's reference file, which agrees with the DPW-8 grid's surface (reference/oat15a_surface_deck.dat)
# within 2.2e-5 c (RESULTS section 10).
const FOIL = joinpath(REPO, "apps", "airfoil_web", "data", "references", "onera_oat15a.dat")

function oat_mesh()
    dn1 = 0.7 / (RE * sqrt((0.026 * RE^(-1 / 7)) / 2))          # first-cell y+ about 0.7 (flat-plate estimate)
    af = CMeshGen.read_airfoil_dat(FOIL)
    m = CMeshGen.marched_airfoil_mesh(af; n_foil=NFOIL, n_wake=NWAKE, n_normal=NNORMAL, dn1, alpha_deg=ALPHA, te_ds=TE_DS,
                                      wake_aspect=WAKE_ASPECT).mesh
    m.strip === nothing && error("the OAT15A section must give a blunt (C+H) mesh")
    (X=m.X, Y=m.Y, NIW=m.NIW, NIF=m.NIF, NI=m.NI, NJ=m.NJ, strip=m.strip), dn1
end
"A prepared Float64 CPU block. `trip` < 0: no trip (fully turbulent), used for the strip."
function oat_block(nd; trip=TRIP)
    T = Float64
    met = CMeshMetrics.build_metrics(nd.X, nd.Y, nd.NIW, nd.NIF; trip_upper=max(trip, 0.0), trip_lower=max(trip, 0.0),
                                     trip_side=trip < 0 ? :y_sign : :wall_order, scalar_type=T)
    cx, cy, cz, qw, _, _ = build_d3q39_static(T)
    s = M.build_sol_ka(KA.CPU(), met; drot=T(2), cxv=cx, cyv=cy, czv=cz, wv=qw, scalar_type=T)
    s.wall_flux = true; s.fullvisc = Int32(1)
    M.set_airfoil_muscl_ka!(s, nd.X, nd.Y; limiter=:venkat_chord, smooth_coefficient=0.2f0)
    M.set_freestream_ka!(s, MACH, ALPHA); s.nu_lam = hypot(s.uxi, s.uyi) / RE
    M.set_air_sutherland_ka!(s, TEMP)
    M.set_sst_ka!(s; tu_inf=0.001, mu_t_ratio=0.1); M.applyBC_ka!(s, Int32(2)); M.prepare_dt_ka!(s, 0.45f0)
    TURB == "sa" ? M.set_newton_sa!(s; comp=SA_COMP) : M.sst_step_ka!(s; corrected_wall_metric=true)
    s
end
"Rotate the velocity field of both blocks by `deg` degrees (ghosts refreshed); the inflow is unchanged."
function rotate_field!(p, deg)
    cs, sn = cosd(deg), sind(deg)
    for s in (p.c, p.h)
        u = copy(s.ux); v = copy(s.uy); @. s.ux = cs * u - sn * v; @. s.uy = sn * u + cs * v
    end
    M.newton_pair_bc!(p); M.newton_pair_sst_bc!(p)
end
"Wall pressure coefficient of the C block's surface cells (first cell centres), relative to the freestream."
function wall_cp(s)
    g = s.g; r = s.NIW+1+g:s.NIW+s.NIF+g; cs2 = Float64(M._gas_cs2(eltype(s.rho)))
    p = Float64.(Array(view(s.rho, r, g + 1))) .* cs2 .* Float64.(Array(view(s.T, r, g + 1)))
    pinf = Float64(s.rho_inf) * cs2 * Float64(s.T_inf); q = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2)
    (p .- pinf) ./ q
end
"Local Mach number of a block's cells (interior), from the velocity and the temperature: the sound speed scales with sqrt(T)."
function mach_field(s)
    g = s.g; ir = g+1:g+s.NI; jr = g+1:g+s.NJ; U = hypot(Float64(s.uxi), Float64(s.uyi))
    ux = Float64.(Array(view(s.ux, ir, jr))); uy = Float64.(Array(view(s.uy, ir, jr))); T = Float64.(Array(view(s.T, ir, jr)))
    Float32.(MACH .* hypot.(ux, uy) ./ U ./ sqrt.(T ./ Float64(s.T_inf)))
end
"Statistics over t >= t0 (c/U): mean C_L, C_D; C_L standard deviation and half peak-to-peak; frequency from the upward
zero crossings of C_L - mean (St = f c / U, and Hz at the tunnel's conditions)."
function buffet_stats(t, cl, cd, t0)
    k = findall(>=(t0), t); length(k) < 10 && return Dict{String,Any}()
    tt, l, d = t[k], cl[k], cd[k]; lm = mean(l)
    up = Float64[]
    for n in 2:length(l)
        (l[n-1] - lm) < 0 <= (l[n] - lm) && push!(up, tt[n-1] + (tt[n] - tt[n-1]) * (lm - l[n-1]) / (l[n] - l[n-1]))
    end
    a = sqrt(1.4 * 287.05 * TEMP); U = MACH * a
    sm = Dict{String,Any}("CL_mean" => lm, "CD_mean" => mean(d), "CL_std" => std(l), "CL_halfpp" => (maximum(l) - minimum(l)) / 2,
                          "CD_std" => std(d), "crossings" => length(up))
    if length(up) >= 3
        St = (length(up) - 1) / (up[end] - up[1]); sm["St"] = St; sm["f_Hz"] = St * U / CHORD_M
        sm["period_spread"] = (maximum(diff(up)) - minimum(diff(up))) / mean(diff(up))
    end
    sm
end

function job()
    nodes, dn1 = oat_mesh(); st = nodes.strip
    cells = nodes.NI * nodes.NJ + st.NI * st.NJ
    serialize(joinpath(OUT, "mesh_nodes.jls"), (X=nodes.X, Y=nodes.Y, NIW=nodes.NIW, NIF=nodes.NIF, NI=nodes.NI, NJ=nodes.NJ,
                                                 strip=(X=st.X, Y=st.Y, NI=st.NI, NJ=st.NJ)))
    @printf("OAT15A M %.3f, alpha %.2f deg, Re %.3g, trips %.2f c, Sutherland; C+H mesh %d x %d + strip %d x %d = %d cells, dn1 %.2e; flux %s floor %s, SST %s a1 %s; dt %.4f c/U to t %.1f; %d threads\n",
            MACH, ALPHA, RE, TRIP, nodes.NI, nodes.NJ, st.NI, st.NJ, cells, dn1, get(ENV, "LUDWIG_KINETIC_FLUX", "(half-range)"),
            get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"), get(ENV, "LUDWIG_SST_VARIANT", "(default)"), string(CMeshSolverKA.SST_A1_F64), DT, TEND, Threads.nthreads())
    flush(stdout)
    restart = env("RESTART", "")
    local p, m, tm
    steady = Dict{String,Any}()
    if isempty(restart)
        n = length(LEVELS)
        r = M.newton_pair_cold_run(nodes, nd -> oat_block(nd), nd -> oat_block(nd; trip=-1.0); levels=LEVELS, outdir=OUT,
            cflmax=ntuple(_ -> 1e3, n), lintol=0.3, maxit=60, growth=1.5, load_tol=(1e-3, 3e-4, 1e-4)[end-n+1:end],
            window=(10, 15, 20)[end-n+1:end], nsteps=NSTEPS[end-n+1:end], every=5, vortex_relax=0.3)
        p, m = r.p, r.m; steady = r.summary
        KICK != 0 && rotate_field!(p, KICK)
        serialize(joinpath(OUT, "steady_state.jls"), Dict(:c => map(Array, (p.c.rho, p.c.ux, p.c.uy, p.c.T, p.c.tk, p.c.tom, p.c.nut)),
            :h => map(Array, (p.h.rho, p.h.ux, p.h.uy, p.h.T, p.h.tk, p.h.tom, p.h.nut)), :gam => p.c.gam))
        U = hypot(p.c.uxi, p.c.uyi); tm = M.newton_pair_time_init(p; dt=DT / U)
        @printf("steady start done: CL %.5f CD %.5f, %.0f s\n", steady["final_CL"], steady["final_CD"], steady["solve_seconds"]); flush(stdout)
    else
        cn = (X=nodes.X, Y=nodes.Y, NIW=nodes.NIW, NIF=nodes.NIF, NI=nodes.NI, NJ=nodes.NJ); hn = M.newton_pair_strip_nodes(st)
        p = M.newton_pair_build(oat_block(cn), oat_block(hn; trip=-1.0), cn, hn); tm = M.newton_pair_time_load!(restart, p)
        # DT applies on a restart too (19 Nov 2026: the loader keeps the file's step, so DT was ignored). A changed step
        # restarts the BDF history with one BDF1 step, since BDF2 assumes two equal steps.
        Ur = hypot(p.c.uxi, p.c.uyi)
        if abs(tm.c.dt * Ur - DT) > 1e-9 * DT
            @printf("restart time step %.4f c/U replaced by DT %.4f c/U; first step BDF1\n", tm.c.dt * Ur, DT); flush(stdout)
            for b in (tm.c, tm.h); b.dt = DT / Ur; b.order = 1; end
        end
        m = M.newton_pair_init(p; cfl=50.0, agg=(4, 4))
    end
    U = hypot(p.c.uxi, p.c.uyi)
    # surface cell centres (first row of the C block), from the mesh nodes
    X, Y = nodes.X, nodes.Y; iw = nodes.NIW+1:nodes.NIW+nodes.NIF
    xw = [(X[i, 1] + X[i+1, 1] + X[i, 2] + X[i+1, 2]) / 4 for i in iw]; yw = [(Y[i, 1] + Y[i+1, 1] + Y[i, 2] + Y[i+1, 2]) / 4 for i in iw]
    serialize(joinpath(OUT, "wall_xy.jls"), (x=xw, y=yw))
    wio = open(joinpath(OUT, "wall_cp.bin"), isempty(restart) ? "w" : "a")       # rows: Float64 t (c/U), then NIF Float32 Cp
    fio = FRAMES > 0 ? open(joinpath(OUT, "frames.bin"), isempty(restart) ? "w" : "a") : nothing
    on_step(r) = begin
        if r.step % EVERY_WALL == 0
            write(wio, Float64(r.t * U)); write(wio, Float32.(wall_cp(p.c))); flush(wio)
        end
        if FRAMES > 0 && r.step % FRAMES == 0
            write(fio, Float64(r.t * U)); write(fio, mach_field(p.c)); write(fio, mach_field(p.h)); flush(fio)
        end
        r.step % 20 == 0 && (@printf("t %8.3f c/U  CL % .5f CD %.5f  inner %2d gmres %4d res %.1e->%.1e\n", r.t * U, r.cl, r.cd,
                                     r.inner, r.gmres, r.first, r.final); flush(stdout))
    end
    nsteps = round(Int, (TEND - tm.c.t * U) / DT)
    run = try
        M.newton_pair_time_march!(p, m, tm; nsteps, csv=joinpath(OUT, "history.csv"), on_step, quiet=true,
                                  checkpoint=joinpath(OUT, "restart.jls"), every_checkpoint=EVERY_CHECKPOINT,
                                  cfl=CFL_INNER, inner_max=INNER_MAX, inner_tol=INNER_TOL, delta=0.3, lintol=0.3, maxit=60, cfl_adapt=CFL_ADAPT)
    finally
        close(wio); fio === nothing || close(fio)
    end
    lines = readlines(joinpath(OUT, "history.csv"))[2:end]
    v = [parse.(Float64, split(l, ',')[1:4]) for l in lines]
    t = [x[2] * U for x in v]; cl = [x[3] for x in v]; cd = [x[4] for x in v]
    ts = isnan(TSTAT) ? t[end] / 2 : TSTAT
    sm = buffet_stats(t, cl, cd, ts)
    inner = [r.inner for r in run.records]
    merge!(sm, Dict{String,Any}("mach" => MACH, "alpha" => ALPHA, "re" => RE, "cells" => cells, "nfoil" => NFOIL, "nwake" => NWAKE,
        "nnormal" => NNORMAL, "dn1" => dn1, "dt_cU" => DT, "t_end_cU" => t[end], "t_stat_cU" => ts, "kick_deg" => KICK,
        "flux" => get(ENV, "LUDWIG_KINETIC_FLUX", ""), "floor" => get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", ""),
        "sst_variant" => get(ENV, "LUDWIG_SST_VARIANT", ""), "turbulence" => TURB, "sa_comp" => SA_COMP, "inner_mean" => mean(inner), "inner_max_hits" => count(==(INNER_MAX), inner),
        "job_seconds" => time() - JOB_START, "march_seconds" => run.seconds))
    isempty(steady) || (sm["steady_CL"] = steady["final_CL"]; sm["steady_CD"] = steady["final_CD"]; sm["steady_seconds"] = steady["solve_seconds"])
    open(io -> TOML.print(io, sm), joinpath(OUT, "summary.toml"), "w")
    @printf("JOB DONE: t %.1f c/U, CL mean %.4f std %.4f, CD mean %.5f, St %.4f (%.1f Hz), %d crossings; inner %.1f (max hits %d), %.0f s\n",
            t[end], get(sm, "CL_mean", NaN), get(sm, "CL_std", NaN), get(sm, "CD_mean", NaN), get(sm, "St", NaN), get(sm, "f_Hz", NaN),
            get(sm, "crossings", 0), mean(inner), count(==(INNER_MAX), inner), time() - JOB_START)
end
job()
