# Test of the block-ILU(0) preconditioner (cav_krylov.jl; 25 Nov 2026).
#  (1) exactness where no fill is lost: a dense block matrix (any order), a block-tridiagonal matrix (natural order): F \ (A x) = x.
#  (2) on a saved state's own systems A = J + M / dt (time-accurate, one step for all cells) and A = J + M / dtau (the steady
#      solve's local step at a CFL number): the direct factorisation as the reference, GMRES with BILU(0) in the natural and in
#      the line order: iterations to 1e-6 and to 1e-10 of the right-hand side, times, the error against the direct solution.
#      and with the multigrid cycle (columns merged in pairs along the stream, line-ordered BILU(0) smoothing) with 1 and 2 sweeps.
#   julia --startup-file=no --threads=6 --project=src test_krylov.jl <tag> [dt=0.005,0.01,0.02,0.05] [cfl=200,1e4] [maxit=200] [orders=line]
include(joinpath(@__DIR__, "..", "cav_lin.jl")); include(joinpath(@__DIR__, "..", "cav_krylov.jl"))
using Random
rng = MersenneTwister(7)
# (1a) dense block matrix, random order
let NB = 3, n = 6
    A = sparse(randn(rng, NB * n, NB * n) + 10I); x = randn(rng, NB * n); F = bilu0(A, NB; perm=randperm(rng, n))
    @printf("dense block matrix, random order: error %.1e (%s)\n", norm(F \ (A * x) - x), norm(F \ (A * x) - x) < 1e-10 ? "PASS" : "FAIL")
end
# (1b) block-tridiagonal matrix, natural order
let NB = 4, n = 60
    D = zeros(NB * n, NB * n)
    for c in 1:n, d in -1:1
        1 <= c + d <= n || continue
        D[NB*(c-1)+1:NB*c, NB*(c+d-1)+1:NB*(c+d)] .= randn(rng, NB, NB) .+ (d == 0 ? 6I(NB) : zeros(NB, NB))
    end
    A = sparse(D); x = randn(rng, NB * n); F = bilu0(A, NB)
    @printf("block-tridiagonal matrix, natural order: error %.1e (%s)\n", norm(F \ (A * x) - x), norm(F \ (A * x) - x) < 1e-10 ? "PASS" : "FAIL")
end
length(ARGS) >= 1 || exit()
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = S.q
foreach(println, apply_options!(saved_options(S))); n = ncell(C); BLAS.set_num_threads(4); maxit = parse(Int, get(kv, "maxit", "200"))
t = @elapsed J = jacobian(C, q); Mm = mass_matrix(C, q); R = residual(C, q); b = -vec(R)
@printf("%s: %d x %d cells, %d unknowns, %d entries; Jacobian %.1f s\n", tag, G.NI, G.NJ, NQ * n, nnz(J), t)
qv = reshape(q, NQ, n); lam = [(hypot(G.Six[i, j], G.Siy[i, j]) + hypot(G.Six[i+1, j], G.Siy[i+1, j]) + hypot(G.Sjx[i, j], G.Sjy[i, j]) + hypot(G.Sjx[i, j+1], G.Sjy[i, j+1])) / 2 for i in 1:G.NI, j in 1:G.NJ]
function localstep(cfl)
    d = zeros(NQ * n)
    for c in 1:n
        _, c2 = eos(P, qv[1, c], qv[4, c]); d[NQ*(c-1)+1:NQ*c] .= (hypot(qv[2, c], qv[3, c]) + sqrt(c2)) * lam[c] / (cfl * G.vol[c])
    end
    d
end
cases = vcat([("time step " * s, fill(P.U / parse(Float64, s), NQ * n)) for s in split(get(kv, "dt", "0.005,0.01,0.02,0.05"), ',')],
    [("local step, CFL " * s, localstep(parse(Float64, s))) for s in split(get(kv, "cfl", "200,1e4"), ',')])
for (name, dtinv) in cases
    A = J + Diagonal(dtinv) * Mm; tl = @elapsed F0 = lu(A); xr = F0 \ b
    @printf("%s: direct factorisation %.1f s\n", name, tl); flush(stdout)
    for (oname, perm) in (("natural order", collect(1:n)), ("line order", line_order(G.NI, G.NJ)))
        occursin(split(oname)[1], get(kv, "orders", "line")) || continue      # orders=natural,line for both (the natural order has never converged)
        tf = @elapsed F = bilu0(A, NQ; perm)
        for tol in (1e-6, 1e-10)
            ts = @elapsed ((x, its, ok) = gmres_lu(A, b, F; tol, maxit))
            @printf("   BILU(0), %-13s factorised in %.2f s; GMRES to %.0e: %3d iterations%s, %.2f s; error against the direct solution %.1e\n", oname, tf, tol, its, ok ? "" : " (NOT converged)", ts, norm(x - xr) / norm(xr))
        end
        flush(stdout)
    end
    for nu in (1, 2)                                            # the multigrid cycle (levels along the stream, line-ordered BILU(0) smoothing)
        tf = @elapsed Mg = mg_setup(A, NQ, G.NI, G.NJ; nu)
        for tol in (1e-6, 1e-10)
            ts = @elapsed ((x, its, ok) = gmres_lu(A, b, Mg; tol, maxit))
            @printf("   multigrid V(%d,%d), %d levels, set up in %.2f s; GMRES to %.0e: %3d iterations%s, %.2f s; error against the direct solution %.1e\n", nu, nu, length(Mg.levels), tf, tol, its, ok ? "" : " (NOT converged)", ts, norm(x - xr) / norm(xr))
        end
        flush(stdout)
    end
end
println("DONE test_krylov ", tag)
