# Benchmark B-3 (ledger section 1): global linear stability of a converged state of the port. A perturbation
# q' = qhat exp(lambda t) of  M dq/dt = -R(q)  satisfies  (J + lambda M) qhat = 0  (J = dR/dq exact, M = V dU/dq): unstable
# when Re(lambda) > 0; Strouhal number Im(lambda) c / (2 pi U). Shift-invert Arnoldi about sigma, as the transonic tool
# (../transonic/unsteady/global_modes.jl, modes_near, copied here so that this process loads only cav_lin.jl).
#   julia --startup-file=no --threads=6 --project=src cav_modes.jl <tag> [st=0,0.1,0.3] [growth=0] [m=60] [nev=6]
#   st: Strouhal numbers of the shifts (Im sigma = 2 pi St U); growth: their real part in units of U/c.
# The options of the run that produced the state (comp_bound, laminar_x, production) are taken from its saved arguments.
include(joinpath(@__DIR__, "cav_lin.jl"))
using Random
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
sts = parse.(Float64, split(get(kv, "st", "0,0.1,0.3"), ',')); gr = num("growth", 0.0); m = Int(num("m", 60)); nev = Int(num("nev", 6))
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = S.q
apply_options!(saved_options(S))                                   # the options of the run that produced the state
U = P.U; BLAS.set_num_threads(min(6, Threads.nthreads()))
@printf("%s: %d x %d cells, sigma %.3f, alpha %.2f; loads C_L %.5f C_D %.6f vapour %.3e; options comp_bound %g, laminar_x %g, production %d\n",
    tag, G.NI, G.NJ, P.sigma, P.alpha_deg, S.loads.cl, S.loads.cd, S.loads.vapour, COMP_BOUND[], SST_LAMINAR_X[], SST_PRODUCTION[])
t = time(); J = jacobian(C, q); Mm = mass_matrix(C, q); @printf("Jacobian %d nonzeros, %.0f s\n", nnz(J), time() - t); flush(stdout)
# typical magnitudes of the unknowns (the iteration runs in q / scale)
qv = reshape(q, NQ, :)
scale = vec(vcat(max.(abs.(qv[1:1, :]), 1.0), fill(U, 2, size(qv, 2)), ones(1, size(qv, 2)), max.(abs.(qv[5:5, :]), 1e-3 * U^2), max.(abs.(qv[6:6, :]), P.winf)))

"Shift-invert Arnoldi (global_modes.jl): m steps of (J + sigma M)^(-1) M; eigenvalues nearest sigma first, residuals on row-equilibrated equations, vectors, Arnoldi estimates."
function modes_near(J, Mm, sigma; m=60, nev=8, seed=1, scale=ones(size(J, 1)))
    N = size(J, 1); F = direct_lu(J + sigma * Mm)
    rng = MersenneTwister(seed); V = zeros(ComplexF64, N, m + 1); H = zeros(ComplexF64, m + 1, m)
    v = randn(rng, ComplexF64, N); V[:, 1] = v ./ norm(v)
    for k in 1:m
        w = (F \ (Mm * (scale .* V[:, k]))) ./ scale
        for pass in 1:2, j in 1:k
            h = dot(view(V, :, j), w); H[j, k] += h; w .-= h .* view(V, :, j)
        end
        H[k+1, k] = norm(w); V[:, k+1] = w ./ H[k+1, k]
    end
    E = eigen(H[1:m, 1:m]); mu = E.values; lam = sigma .- 1 ./ mu
    ord = sortperm(abs.(mu); rev=true)[1:min(nev, m)]
    vecs = [scale .* (V[:, 1:m] * E.vectors[:, k]) for k in ord]
    D = 1 ./ max.(vec(maximum(abs, J * Diagonal(scale); dims=2)), floatmin())
    res = [(Jq = D .* (J * qq); Mq = D .* (Mm * qq); norm(Jq .+ lam[k] .* Mq) / (norm(Jq) + abs(lam[k]) * norm(Mq))) for (k, qq) in zip(ord, vecs)]
    ritz = [abs(H[m+1, m]) * abs(E.vectors[m, k]) / (norm(view(E.vectors, :, k)) * abs(mu[k])) for k in ord]
    lam[ord], res, vecs, ritz
end

out = Any[]
for st in sts
    sigma = complex(gr * U, 2pi * st * U); t1 = time()
    lam, res, vecs, ritz = modes_near(J, Mm, sigma; m, nev, scale)
    @printf("shift St %.3f, growth %+.3f U/c (%.0f s):\n", st, gr, time() - t1)
    for k in eachindex(lam)
        # where the mode lives: the share of its (scaled) composition part in the cells with vapour
        qa = reshape(vecs[k] ./ scale, NQ, :)
        amp = [norm(view(qa, :, c)) for c in axes(qa, 2)]; cm = argmax(amp); im_ = (cm - 1) % G.NI + 1; jm_ = (cm - 1) ÷ G.NI + 1      # where the mode is largest
        @printf("  growth rate %+.5f U/c, St %.5f   residual %.1e, Arnoldi %.1e; composition share of the mode %.2f; largest at cell (%d, %d), x %.4f, wall distance %.1e (%.0f %% of the mode within 0.02 chord of it)\n",
            real(lam[k]) / U, imag(lam[k]) / (2pi * U), res[k], ritz[k], norm(qa[4, :]) / norm(qa), im_, jm_, G.xc[im_, jm_], G.wd[im_, jm_],
            100 * sqrt(sum(abs2, amp[c] for c in eachindex(amp) if hypot(G.xc[c] - G.xc[im_, jm_], G.yc[c] - G.yc[im_, jm_]) < 0.02) / sum(abs2, amp)))
    end
    flush(stdout); push!(out, (; st, growth=gr, lam, res, ritz, vecs))
end
serialize(joinpath(RESULTS, tag, "modes.jls"), (; tag, U, sts, out))
println("DONE cav_modes ", tag)
