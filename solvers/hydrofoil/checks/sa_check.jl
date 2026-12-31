# Check of the port's Spalart-Allmaras option (3 Dec 2026, cross-transfer plan item T4; cav_lin.jl SA_ON, sa_cell): at a saved SST
# state converted as run_case.jl's sa_init=1 does (nt = k / omega, omega at the free stream's value), the exact Jacobian's product J v
# against central differences of the residual along random directions scaled to the unknowns (the operator's switches can spoil a
# few cells: quantiles reported), and the sizes of the residual's rows over their references.
#   julia --startup-file=no --threads=4 --project=src sa_check.jl <tag> [key=value ...]
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
using Random; Random.seed!(13)
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind)
foreach(println, apply_options!(merge(filter(p -> p[1] != "kwlag" && p[1] != "kwexact", saved_options(S)), kv, Dict("turb" => "sa"))))
P = deepcopy(S.par); derive!(P); C = Cav(G, P)
q = copy(S.q)
for j in axes(q, 3), i in axes(q, 2); q[5, i, j] = max(q[5, i, j] / q[6, i, j], 1e-3 * P.kinf); q[6, i, j] = P.winf; end
quantile_(e, f) = sort(e)[clamp(round(Int, f * length(e)), 1, length(e))]
ref = reference(C); R0 = residual(C, q)
@printf("%s converted to SA: nt_inf %.3e (nu %.3e); residual over the reference by row: %s\n", tag, P.kinf, P.nu, join([@sprintf("%.2e", x) for x in norms(C, R0) ./ ref], " "))
J = jacobian(C, q); scl = [maximum(abs.(view(q, v, :, :))) for v in 1:NQ]
for t in 1:3
    v = zeros(size(q)); for j in axes(q, 3), i in axes(q, 2), m in 1:NQ; v[m, i, j] = scl[m] * randn(); end
    v[4, :, :] .= 0.0                                             # wetted: no composition
    v[5, :, :] .*= view(q, 5, :, :) ./ scl[5]                       # nt moved in proportion to itself (positive)
    h = 1e-7; Rp = residual(C, q .+ h .* v); Rm = residual(C, q .- h .* v)
    fd = vec(Rp .- Rm) ./ (2h); jv = J * vec(v)
    e = abs.(jv .- fd) ./ (abs.(fd) .+ 1e-6 * maximum(abs.(fd)))
    e5 = [e[k] for k in eachindex(e) if (k - 1) % NQ + 1 == 5]
    @printf("J v against central differences, direction %d: relative error quantiles 50 %% %.1e, 99 %% %.1e, 99.9 %% %.1e, largest %.1e; |J v - fd| / |fd| %.1e; the nt row alone: 50 %% %.1e, 99 %% %.1e\n",
        t, quantile_(e, 0.5), quantile_(e, 0.99), quantile_(e, 0.999), maximum(e), norm(jv .- fd) / norm(fd), quantile_(e5, 0.5), quantile_(e5, 0.99))
end
