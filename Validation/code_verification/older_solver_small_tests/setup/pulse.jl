# pulse.jl : a small pressure pulse in liquid at rest runs to the outlet (fixed pressure) or to the inlet (open) of a plain channel; what comes back?
# The outlet is the right end, the pulse runs along x; or the inlet is the upper face, the pulse runs along y.
# Same solver calls as in the flow past a section, on a plain mesh. Liquid at rest, no section, no vapour.
#   julia --startup-file=no --threads=1 --project=src Validation/code_verification/older_solver_small_tests/setup/pulse.jl outlet 400 4 1 0.01 0.5 0.02 1e-3 0.7 0.85 0.004 0.85 cpu my_results/outlet
#   julia --startup-file=no --threads=1 --project=src Validation/code_verification/older_solver_small_tests/setup/pulse.jl inlet 400 100 4 1 0.35 0.08 1e-3 0.6 0.72 0.02 1.2 cpu my_results/inlet
# Inputs: side, cells, cells, length, height, start and width of the pulse, its strength, places of the two probes, width of the probes, length of the run, processor or card, folder.
const PL_ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))   # the repository
length(ARGS) == 14 || error("usage: pulse.jl side n nj L H q0 w eps p1 p2 band T_over_c cpu|gpu outdir")
const PL_SIDE = ARGS[1]; PL_SIDE in ("inlet", "outlet") || error("side must be inlet or outlet")
const PL_N = parse(Int, ARGS[2]); const PL_NJ = parse(Int, ARGS[3]); const PL_L = parse(Float64, ARGS[4]); const PL_H = parse(Float64, ARGS[5])
const PL_Q0 = parse(Float64, ARGS[6]); const PL_W = parse(Float64, ARGS[7]); const PL_EPS = parse(Float64, ARGS[8])
const PL_P1 = parse(Float64, ARGS[9]); const PL_P2 = parse(Float64, ARGS[10]); const PL_BAND = parse(Float64, ARGS[11])
const PL_TC = parse(Float64, ARGS[12]); const PL_DEV = ARGS[13]; PL_DEV in ("cpu", "gpu") || error("device must be cpu or gpu")
const PL_OUT = ARGS[14]
const PL_AXIS = PL_SIDE == "outlet" ? 1 : 2                      # pulse axis: x toward the i-end outlet, y toward the j-face inlet
const PL_XB = PL_AXIS == 1 ? PL_L : PL_H
PL_Q0 < PL_P1 < PL_P2 < PL_XB || error("need q0 < p1 < p2 < boundary along the pulse axis")
PL_P1 - PL_Q0 > 3PL_W || error("probe 1 lies inside the initial pulse (need p1-q0 > 3w)")
PL_XB - PL_P2 > 3PL_W || error("reflected and incident windows overlap at probe 2 (need boundary-p2 > 3w)")
PL_Q0 > 3PL_W || error("the initial pulse must not touch the opposite boundary (need q0 > 3w)")
const PL_RE = parse(Float64, get(ENV, "TOPO_RE", "8.0e5")); const PL_CFL = parse(Float64, get(ENV, "TOPO_CFL", "0.30"))
const PL_ADM = Symbol(get(ENV, "TOPO_SPECIES_ADMISSION", "deferred")); PL_ADM in (:immediate, :deferred) || error("TOPO_SPECIES_ADMISSION")
const PL_A2LF = parse(Float64, get(ENV, "TOPO_A2L", "1.4")); const PL_SIGMA = parse(Float64, get(ENV, "TOPO_SIGMA", "6.0"))

include(joinpath(PL_ROOT, "tools", "halt_guard.jl"))
ENV["TOPO_GLOBALDT"] = "1"
using KernelAbstractions, Printf, SHA, Dates, Statistics
const LBM_F = Float32; const F = Float32
include(joinpath(PL_ROOT, "src", "collision", "lattice.jl")); const PL_CX, PL_CY, PL_CZ, PL_WT, _, _ = build_d3q39_static()
include(joinpath(PL_ROOT, "src", "cmesh", "cmesh_gen.jl"));       using .CMeshGen
include(joinpath(PL_ROOT, "src", "cmesh", "cmesh_metrics.jl"));   using .CMeshMetrics
include(joinpath(PL_ROOT, "src", "compressible", "cmesh_solver_ka.jl")); using .CMeshSolverKA
include(joinpath(PL_ROOT, "src", "cavitation", "cmesh_cav_tem.jl"));   using .CMeshCavTEM
include(joinpath(PL_ROOT, "src", "cavitation", "cmesh_cav_species.jl")); using .CMeshCavSpecies
const PL_COMMIT = "-"; const PL_TREE = "-"; const PL_DIRTY = false
mkpath(PL_OUT)
@printf("PULSE SOURCE RECEIPT: root=%s commit=%s tree=%s dirty=%s julia=%s utc=%s\n", PL_ROOT, PL_COMMIT, PL_TREE, string(PL_DIRTY), string(VERSION), string(now(UTC)))
@printf("PULSE FIXTURE ARGS: side=%s n=%d nj=%d L=%g H=%g q0=%g w=%g eps=%g p1=%g p2=%g band=%g T/c=%g device=%s\n",
        PL_SIDE, PL_N, PL_NJ, PL_L, PL_H, PL_Q0, PL_W, PL_EPS, PL_P1, PL_P2, PL_BAND, PL_TC, PL_DEV)

if PL_DEV == "gpu"; @eval using CUDA; end
const pl_backend = PL_DEV == "gpu" ? @eval(CUDA.CUDABackend()) : CPU()
const PL_MX = [PL_L * Float64(i - 1) / PL_N for i in 1:PL_N+1, j in 1:PL_NJ+1]
const PL_MY = [PL_H * Float64(j - 1) / PL_NJ for i in 1:PL_N+1, j in 1:PL_NJ+1]
pl_met = build_metrics(PL_MX, PL_MY, 0, PL_N)
s = build_sol_ka(pl_backend, pl_met; drot=2.0f0, cxv=PL_CX, cyv=PL_CY, czv=PL_CZ, wv=PL_WT)
s.outer_mode = Int32(1); fill!(s.outer_face_kind, PL_SIDE == "inlet" ? 0x01 : 0x03)
for name in (:outer_ref_r, :outer_ref_mx, :outer_ref_my, :outer_ref_e)
    setproperty!(s, name, CMeshSolverKA._dev(pl_backend, zeros(Float32, PL_N, PL_NJ)))
end
s.wall_flux = true; s.recon = Int32(1); s.fullvisc = Int32(1); s.sponge_sigma = 0.0f0; s.sst = false
set_freestream_ka!(s, 0.2, 0.0; pg_correction=false)
const PL_U = sqrt(Float64(s.uxi)^2 + Float64(s.uyi)^2)
s.nu_lam = Float32(PL_U / PL_RE); s.cav = Int32(4)
tem = build_tem(s; sigma=PL_SIGMA, Cprod=100.0, Cdest=5.0, ratio=100.0, vfloor=false, eos=1, exact_reference=true,
                eps_pv=0.1, wallis=1, Tmin=1.2f0, rate_ref_pv=true, arecon=0, vaploc=1.0, a2l_frac=PL_A2LF, chord_m=0.150)
tem.omega = 1.0f0; tem.src_smooth = 0.0f0; tem.src_jac = Int32(0); CMeshSolverKA.GLOBAL_DT[] = 1
const PL_PREF, pl_a2m = tem_ambient(tem, s)
set_farfield_mixture!(s; p_ref=PL_PREF, a2m=pl_a2m, Tmin=tem.Tmin, Tmax=tem.Tmax)
const PL_Q = 0.5 * Float64(s.rho_inf) * PL_U^2; const PL_C = sqrt(pl_a2m)
@printf("OPERATING POINT: U_nominal=%.6g c_liquid=%.6g c/U=%.4f p_ref=%.9g p_v=%.9g sigma=%.6g q=%.9g nu=%.3e pulse dp/q=%.4g\n",
        PL_U, PL_C, PL_C / PL_U, PL_PREF, tem.p_v, (PL_PREF - Float64(tem.p_v)) / PL_Q, PL_Q, s.nu_lam, 2PL_EPS * (PL_C / PL_U)^2)
s.uxi = 0.0f0; s.uyi = 0.0f0
const PL_G = s.g
pl_coord(i, j) = PL_AXIS == 1 ? PL_L * (i - 0.5) / PL_N : PL_H * (j - 0.5) / PL_NJ
# Inlet mode: the i-ends are fixed-pressure outlets that answer the y-uniform pulse at once; their influence travels
# inward at c, so the bands use only the central third of the width and the horizon must stay below (L/3)/c.
pl_central(i) = PL_AXIS == 1 || abs(PL_L * (i - 0.5) / PL_N - PL_L / 2) <= PL_L / 6
pl_band_cells(p) = [(i, j) for i in 1:PL_N, j in 1:PL_NJ if abs(pl_coord(i, j) - p) <= PL_BAND && pl_central(i)]
PL_AXIS == 2 && PL_TC > PL_L / 3 && error("inlet mode: horizon T/c must stay below (L/3) so the end influence does not reach the central bands")
const PL_B1 = pl_band_cells(PL_P1); const PL_B2 = pl_band_cells(PL_P2)
const PL_DX = PL_AXIS == 1 ? PL_L / PL_N : PL_H / PL_NJ
@printf("PROBES: p1 cells=%d p2 cells=%d cell=%.5f cells_per_w=%.1f\n", length(PL_B1), length(PL_B2), PL_DX, PL_W / PL_DX)
isempty(PL_B1) || isempty(PL_B2) && error("empty probe band")
let r = fill(Float32(s.rho_inf), PL_N + 2PL_G, PL_NJ + 2PL_G), ux = zeros(Float32, PL_N + 2PL_G, PL_NJ + 2PL_G), uy = zeros(Float32, PL_N + 2PL_G, PL_NJ + 2PL_G)
    for j in 1:PL_NJ, i in 1:PL_N
        gg = exp(-(pl_coord(i, j) - PL_Q0)^2 / (2PL_W^2))
        r[i+PL_G, j+PL_G] = Float32(Float64(s.rho_inf) * (1 + PL_EPS * gg))
        if PL_AXIS == 1; ux[i+PL_G, j+PL_G] = Float32(PL_C * PL_EPS * gg); else; uy[i+PL_G, j+PL_G] = Float32(PL_C * PL_EPS * gg); end
    end
    copyto!(s.rho, r); copyto!(s.ux, ux); copyto!(s.uy, uy); fill!(s.dtf, 0.0f0)
end
# The species builder checks every ghost against its donor (wall mirror, wake partner, ends): fill the ghosts from
# the perturbed interior with the solver's own boundary law before the EOS projection (uniform-field drivers never
# need this; the maintained acoustic check writes its profile into the ghosts by hand).
CMeshSolverKA.applyBC_ka!(s, Int32(0))
tem_project!(s, tem; defer_pressure_outlet=true)
set_pressure_outlet!(s, tem; p_out=PL_PREF)
seed_channel_reference_ka!(s)
CMeshSolverKA._mixture_pressure_bc!(s, similar(s.rho); conservative_sst=false)
cache = build_species_ka(s, tem; wallmode=Int32(2), reconstruction=true, kinetic=false, eos_precision=:double)
@printf("SPECIES BUILT: admission=%s cfl=%.2f outlet p_out=%.9g inlet_present=%s\n", string(PL_ADM), PL_CFL, s.outlet_p, string(cache.inlet_present))

# ---- march with band sampling (time unit: length/c) ---------------------------------------------------------------
const PL_TEND = PL_TC / PL_C; const PL_DTS = 0.02PL_W / PL_C
const PL_P = zeros(Float32, PL_N + 2PL_G, PL_NJ + 2PL_G)
const pl_csv = open(joinpath(PL_OUT, "probes.csv"), "w")
println(pl_csv, "t_over_c,steps,p1_mean,p1_min,p1_max,p2_mean,p2_min,p2_max")
const pl_rows = Tuple{Float64,Float64,Float64}[]
function pl_sample!()
    copyto!(PL_P, cache.pressure)
    st(cells) = begin v = [(Float64(PL_P[i+PL_G, j+PL_G]) - PL_PREF) / PL_Q for (i, j) in cells]; (mean(v), minimum(v), maximum(v)) end
    a = st(PL_B1); b = st(PL_B2); t = cache.elapsed * PL_C
    push!(pl_rows, (t, a[1], b[1]))
    @printf(pl_csv, "%.9f,%d,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e\n", t, cache.steps, a[1], a[2], a[3], b[1], b[2], b[3])
end
pl_sample!()
let nextt = PL_DTS, t0 = time(), rej = 0
    while cache.elapsed < PL_TEND - 1e-12
        cap = Float32(PL_TEND - cache.elapsed); Float64(cap) > PL_TEND - cache.elapsed && (cap = prevfloat(cap))
        step_species_ka!(cache, Float32(PL_CFL); max_dt=cap, admission=PL_ADM)
        rej += cache.last_retries
        if cache.elapsed >= nextt; pl_sample!(); nextt += PL_DTS; end
    end
    global PL_REJ = rej; global PL_WALL = time() - t0
end
close(pl_csv)
@printf("MARCH DONE: steps=%d rejected_attempts=%d elapsed=%.6f (length/c) wall=%.1f s ledger_mass=%.3e species=%.3e\n",
        cache.steps, PL_REJ, cache.elapsed * PL_C, PL_WALL, cache.last_mass_boundary, cache.last_species_boundary)

# ---- reading : extrema in pre-declared windows, two-probe attenuation, corrected reflection --------
const pl_t = [x[1] for x in pl_rows]; const pl_s1 = [x[2] for x in pl_rows]; const pl_s2 = [x[3] for x in pl_rows]
const PL_D1 = PL_P1 - PL_Q0; const PL_D2 = PL_P2 - PL_Q0; const PL_DB = PL_XB - PL_P2; const PL_D12 = PL_P2 - PL_P1; const PL_TW = 3PL_W
function pl_extremum(sig, tc)
    idx = findall(x -> abs(x - tc) <= PL_TW, pl_t); isempty(idx) && return (NaN, NaN)
    k = idx[argmax(abs.(sig[idx]))]; (sig[k], pl_t[k])
end
const pl_base_idx = findall(x -> x < PL_D1 - PL_TW, pl_t)
const PL_NOISE = length(pl_base_idx) >= 3 ? std(pl_s2[pl_base_idx]) : NaN
const PL_A1, PL_TA1 = pl_extremum(pl_s1, PL_D1); const PL_A2, PL_TA2 = pl_extremum(pl_s2, PL_D2); const PL_AR, PL_TAR = pl_extremum(pl_s2, PL_D2 + 2PL_DB)
const PL_SPEED_ERR = PL_D12 / (PL_TA2 - PL_TA1) - 1
const PL_ATT = (abs(PL_A2) / abs(PL_A1))^(1 / PL_D12)
const PL_RRAW = PL_AR / PL_A2; const PL_RCORR = PL_RRAW / PL_ATT^(2PL_DB)
const PL_RESOLVED = PL_W / PL_DX >= 6
const PL_INCOMPLETE = !(isfinite(PL_A1) && isfinite(PL_A2) && isfinite(PL_AR)) || !(abs(PL_A2) > 5 * PL_NOISE) || !(abs(PL_SPEED_ERR) <= 0.03)
const PL_VERDICT = PL_INCOMPLETE ? "INCOMPLETE" :
                   PL_SIDE == "outlet" ? (-1.10 <= PL_RCORR <= -0.90 ? "OUTLET_AS_DOCUMENTED" : "OUTLET_OFF") :
                   (abs(PL_RCORR) <= 0.05 ? "INLET_NONREFLECTING" : "INLET_REFLECTING")
@printf("PULSE_READING side=%s A1=%.5e@%.4f A2=%.5e@%.4f A_ref=%.5e@%.4f speed_err=%.4f att_per_length=%.5f R_raw=%.4f R_corr=%.4f noise=%.2e resolved=%s\n",
        PL_SIDE, PL_A1, PL_TA1, PL_A2, PL_TA2, PL_AR, PL_TAR, PL_SPEED_ERR, PL_ATT, PL_RRAW, PL_RCORR, PL_NOISE, string(PL_RESOLVED))
println("PULSE_VERDICT=", PL_VERDICT)
open(joinpath(PL_OUT, "SUMMARY.json"), "w") do io
    @printf(io, "{\n  \"side\": \"%s\", \"verdict\": \"%s\", \"commit\": \"%s\", \"tree\": \"%s\", \"dirty\": %s, \"mesh\": \"fixture\",\n", PL_SIDE, PL_VERDICT, PL_COMMIT, PL_TREE, string(PL_DIRTY))
    @printf(io, "  \"n\": %d, \"nj\": %d, \"L\": %g, \"H\": %g, \"q0\": %g, \"w\": %g, \"eps\": %g, \"p1\": %g, \"p2\": %g, \"band\": %g, \"x_b\": %g, \"T_over_c\": %g, \"device\": \"%s\",\n",
            PL_N, PL_NJ, PL_L, PL_H, PL_Q0, PL_W, PL_EPS, PL_P1, PL_P2, PL_BAND, PL_XB, PL_TC, PL_DEV)
    @printf(io, "  \"c_over_U\": %.6f, \"p_ref\": %.9g, \"q\": %.9g, \"sigma\": %.6f, \"admission\": \"%s\", \"cfl\": %.3f, \"cells_per_w\": %.2f,\n", PL_C / PL_U, PL_PREF, PL_Q, (PL_PREF - Float64(tem.p_v)) / PL_Q, string(PL_ADM), PL_CFL, PL_W / PL_DX)
    @printf(io, "  \"steps\": %d, \"rejected_attempts\": %d, \"elapsed_over_c\": %.9f,\n", cache.steps, PL_REJ, cache.elapsed * PL_C)
    @printf(io, "  \"A1\": %.6e, \"t_A1\": %.6f, \"A2\": %.6e, \"t_A2\": %.6f, \"A_ref\": %.6e, \"t_A_ref\": %.6f,\n", PL_A1, PL_TA1, PL_A2, PL_TA2, PL_AR, PL_TAR)
    @printf(io, "  \"speed_err\": %.6f, \"att_per_length\": %.6f, \"R_raw\": %.6f, \"R_corr\": %.6f, \"noise\": %.6e, \"resolved\": %s\n}\n", PL_SPEED_ERR, PL_ATT, PL_RRAW, PL_RCORR, PL_NOISE, string(PL_RESOLVED))
end
println("PULSE DONE ", string(now(UTC)))
