# Verification of the time-accurate march of cav_lin.jl (25 Nov 2026).
#  (1) the conserved vector against the mass matrix: (U(q + h v) - U(q - h v)) / 2h = M v for a random direction v.
#  (2) the order in time: from a saved state the same interval T is marched with n, 2n and 4n steps by each scheme, and the
#      state at T compared with a reference (the second-order scheme with two corrections and 16n steps). A scheme of order p
#      shows errors falling by 2^p from row to row.
#      schemes: euler (linearised implicit Euler, the default), euler+1 (one correction a step), bdf2 (no correction), bdf2+1.
#   julia --startup-file=no --threads=6 --project=src test_time.jl <tag> [T=0.04] [n=4] [tscale=4] [trust=mix] [schemes=euler,euler+1,bdf2,bdf2+1]
# The operator options are those of the run that made the state. A march that was shortened or refused on the way (the time
# reached is not T) is marked: its row is not a test of the order.
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
using Random
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q0 = S.q
foreach(println, apply_options!(saved_options(S))); ref = reference(C)
T = num("T", 0.04); n0 = Int(num("n", 4)); tscale = num("tscale", 4.0); trust = Symbol(get(kv, "trust", "mix"))
@printf("%s: %d x %d cells, sigma %.3f; interval %.4f chord times, coarsest step %.2e\n", tag, G.NI, G.NJ, P.sigma, T, T / n0)

# (1) conserved vector against the mass matrix
rng = MersenneTwister(1); v = randn(rng, size(q0)); v .*= 1e-3 .* max.(abs.(q0), 1e-6); h = 1e-4
fd = (conserved(C, q0 .+ h .* v) .- conserved(C, q0 .- h .* v)) ./ (2h); mv = mass_matrix(C, q0) * vec(v)
@printf("conserved vector against the mass matrix: largest difference %.2e of the largest entry %.2e (%s)\n", maximum(abs, fd .- mv), maximum(abs, mv), maximum(abs, fd .- mv) < 1e-7 * maximum(abs, mv) ? "PASS" : "FAIL")

"March T with n steps; returns the state, the loads, the time reached, the wall time and the largest unsteady residual of the last step."
function march(n, scheme, ncorr)
    io = IOBuffer(); q = copy(q0); dt = T / n; t = time()
    newton!(C, q; steps=n, cfl=dt, growth=1.0, cflmax=dt, cflmin=dt / 1000, cflramp=1.0, timestep=:global, tscheme=scheme, tcorr=ncorr, tscale, trust, tupdate=:log, tlim=3.0, tol=0.0, verbose=false, ref, log=io)
    lines = split(String(take!(io)), '\n'; keepempty=false); m = match(r"; t ([0-9.]+) \(dt", lines[end]); u = match(r"unsteady ([0-9.e+-]+)", lines[end])
    (; q, L=loads(C, q), t=m === nothing ? NaN : parse(Float64, m[1]), secs=time() - t, uns=u === nothing ? NaN : parse(Float64, u[1]), short=count(l -> occursin("refused", l) || occursin("limit:", l), lines))
end
R = march(16 * n0, :bdf2, 2)
@printf("reference (bdf2, two corrections, %d steps, %.0f s): C_L %.7f  C_D %.8f  vapour %.6e; time reached %.5f; unsteady residual %.1e\n", 16 * n0, R.secs, R.L.cl, R.L.cd, R.L.vapour, R.t, R.uns)
dn(q) = sqrt(sum(abs2, (q[1, :, :] .- R.q[1, :, :]) .* sqrt.(G.vol)) / sum(G.vol))                       # root-mean-square density difference
da(q) = sqrt(sum(abs2, (q[4, :, :] .- R.q[4, :, :]) .* sqrt.(G.vol)) / sum(G.vol))                       # and composition difference
for name in split(get(kv, "schemes", "euler,euler+1,bdf2,bdf2+1"), ',')
    scheme = startswith(name, "bdf2") ? :bdf2 : :euler; ncorr = occursin('+', name) ? parse(Int, split(name, '+')[2]) : 0
    println(name, ":"); prev = nothing
    for n in (n0, 2n0, 4n0)
        M = march(n, scheme, ncorr); e = (abs(M.L.cl - R.L.cl), abs(M.L.cd - R.L.cd), abs(M.L.vapour - R.L.vapour), dn(M.q), da(M.q))
        ord = prev === nothing ? "" : @sprintf("   orders %s", join([@sprintf("%.2f", log2(prev[k] / e[k])) for k in 1:5], " "))
        @printf("  dt %.3e (%2d steps, %4.0f s)  errors: C_L %.2e  C_D %.2e  vapour %.2e  density %.2e  composition %.2e%s%s\n", T / n, n, M.secs, e..., ord,
            (abs(M.t - T) > 1e-9 || M.short > 0) ? @sprintf("   NOT A CLEAN MARCH: time reached %.5f, %d shortened or refused steps", M.t, M.short) : "")
        flush(stdout); prev = e
    end
end
println("DONE test_time ", tag)
