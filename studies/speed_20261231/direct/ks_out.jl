# ks_out.jl <repo> <campaign folder> <state.jls> <out.jls> [n]: the transonic solver's exact matrix (dual route) at a stored flow, timed, written to a file; with a fifth argument compared with that file
using Serialization, Printf, Random
rm(ARGS[4]; force=true); ENV["STAGE20_JAC"] = "dual"
include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin.jl"))
st = deserialize(ARGS[3]); L = load_job(joinpath(ARGS[2], st.dir); level=st.level, vortex=isodd(length(st.x))); x = copy(st.x); setq!(L, x)
t1 = @elapsed jacobian(L, x; verbose=false); J, i = jacobian(L, x; verbose=true); ts = [@elapsed(jacobian(L, x; verbose=false)) for _ in 1:3]
@printf("%s level %d, %d unknowns, %s, %d threads: first %.1f s, then %s s; leak %.1e\n", st.dir, st.level, length(x), is_sa(L) ? "SA" : "SST", Threads.nthreads(), t1, join(round.(ts; digits=2), " "), i.leak)
Random.seed!(1); v = scale_vector(L, x) .* randn(length(x)); a = J * v; b = dual_directional(L, x, v); @printf("matrix times a vector against the direct derivative: %.1e\n", norm(a - b) / norm(b))
R = zeros(eltype(dual_twin(L).s.rho), length(x)); tw = dual_twin(L); t6 = minimum(@elapsed(residual_g!(R, tw)) for _ in 1:5); R0 = zeros(length(x)); t0 = minimum(@elapsed(residual!(R0, L)) for _ in 1:5); @printf("one residual %.4f s, with six derivatives %.4f s\n", t0, t6)
gl, gd = load_gradient(L, x); serialize(ARGS[4], (; J, gl, gd))
if length(ARGS) > 4
    o = deserialize(ARGS[5]); r = 1 ./ max.(vec(maximum(abs, o.J; dims=2)), 1e-300); d = abs.(nonzeros(sparse(Diagonal(r)) * (J - o.J)))
    @printf("same pattern: %s (%d and %d entries); largest difference over the row's largest entry %.1e; load gradients %.1e %.1e\n", J.colptr == o.J.colptr && J.rowval == o.J.rowval, nnz(J), nnz(o.J), maximum(d; init=0.0), maximum(abs, gl - o.gl) / maximum(abs, gl), maximum(abs, gd - o.gd) / maximum(abs, gd))
end
