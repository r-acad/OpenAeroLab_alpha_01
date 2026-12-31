# Stage 20 (development notes section 58): direct Newton iteration on the steady system, from a saved job state or a saved stage-20 state.
#   <flux env> julia --startup-file=no --threads=8 --project=src newton_run.jl <out tag> <results/job> <level> [key=value ...]
# keys: steps (20), cfl (Inf: pure Newton), growth (10), cflmax (Inf), tol (1e-12), tol6 (1e-9: all six residuals, see direct_newton!), start (a work/<tag>_state.jls to start from instead of the job's state),
#       ref (a work/<tag>_state.jls whose stored reference norms are used), vortex (true),
#       grad (10 Dec 2026, opt-in, ledger section 146: lsq = the solver's gradient, default, unchanged; central or unweighted = the
#       steady driver's RECON_GRAD replacements, grad_variants.jl; stored in the saved state, which spectrum_run.jl then follows)
include(joinpath(@__DIR__, "exact_lin.jl"))
include(joinpath(@__DIR__, "grad_variants.jl"))   # definitions only; used under grad= (10 Dec 2026)
out = ARGS[1]; dir = ARGS[2]; level = parse(Int, ARGS[3])
kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[4:end])
num(k, d) = parse(Float64, get(kv, k, string(d)))
L = load_job(joinpath(CAMPAIGN, dir); level, vortex=get(kv, "vortex", "true") == "true"); s = L.s
GRAD = get(kv, "grad", "lsq"); GRAD in ("lsq", "central", "unweighted") || error("grad must be lsq, central or unweighted")
GRAD != "lsq" && apply_grad!(s, GRAD)
x = getq(L)
if haskey(kv, "start")
    st = deserialize(joinpath(@__DIR__, "work", kv["start"] * "_state.jls")); length(st.x) == length(x) || error("start state has another size")
    x = copy(st.x); setq!(L, x)
end
# reference norms: the cold (freestream) residual of this mesh and flux, as the campaign's "over cold"
ref = if haskey(kv, "ref")
    deserialize(joinpath(@__DIR__, "work", kv["ref"] * "_state.jls")).ref
else
    cold_reference(L)
end
@printf("%s: %s level 1/%d, %d x %d, %d unknowns; flux %s floor %s SST %s; threads %d\n", out, dir, level, s.NI, s.NJ, nunk(L),
    get(ENV, "LUDWIG_KINETIC_FLUX", "default"), get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"), get(ENV, "LUDWIG_SST_VARIANT", "default"), Threads.nthreads())
@printf("reference (cold) norms: %s\n", string(round.(ref; sigdigits=4))); flush(stdout)
t0 = time()
x, hist, ref = direct_newton!(L, x; steps=Int(num("steps", 20)), tol=num("tol", 1e-12), cfl=num("cfl", Inf), growth=num("growth", 10), cflmax=num("cflmax", Inf), r=2, ref, tol6=num("tol6", 1e-9))
R = residual(L, x); six = collect(residual_norms(L, R)) ./ ref; cl, cd = loads(L, x)
@printf("END %s: %d Newton steps, %.0f s; six/cold %s; CL %.10f CD %.10f; Gamma %.3e\n", out, length(hist) - 1, time() - t0,
    string(round.(six; sigdigits=3)), cl, cd, L.vortex ? x[end] : Float64(s.gam))
serialize(joinpath(@__DIR__, "work", out * "_state.jls"), (; x, ref, hist, dir, level, cl, cd, six, grad=GRAD,
    env=Dict(k => get(ENV, k, "") for k in ("LUDWIG_KINETIC_FLUX", "LUDWIG_KINETIC_SHEAR_FLOOR", "LUDWIG_SST_VARIANT", "LUDWIG_ROE_ENTROPY_FLOOR", "LUDWIG_AUSM_MINF"))))
