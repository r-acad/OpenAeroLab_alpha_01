# First checks of cav_lin.jl on a coarse mesh: constants, free-stream residual, the Jacobian against a directional derivative.
#   julia --startup-file=no --threads=8 --project=src test_first.jl
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
using Random
foil = joinpath(@__DIR__, "..", "data", "naca66mod312_a08.dat")
P = make_par(; sigma=0.842, alpha_deg=4.0, Re=2.05e6)
@printf("U %.6f  q_inf %.6e  p_v %.6e  rho_l %.8f  rho_v %.6e  a2l %.5f  p_ref %.6e  (target %.6e)  c2 %.5f  Minf2 %.4e  kprod %.4e\n",
    P.U, P.qinf, P.pv, P.rl, P.rv, P.a2l, P.pref, P.pv + P.sigma * P.qinf, P.a2m, P.minf2, P.kprod)
t0 = time(); G = tunnel_mesh(foil; alpha_deg=4.0, n_foil=128, n_wake=32, n_normal=48, dn1=2e-4)
@printf("mesh %d x %d (wake %d, foil %d), %.1f s; outer kinds %s; smallest volume %.2e\n", G.NI, G.NJ, G.NIW, G.NIF, time() - t0, string(sort(unique(G.kind))), minimum(G.vol))
C = Cav(G, P); q = freestream(C)
t0 = time(); R = residual(C, q); t1 = time() - t0; t0 = time(); R = residual(C, q)
@printf("residual: %.3f s first, %.4f s second; norms %s\n", t1, time() - t0, string(round.(norms(C, R); sigdigits=3)))
L = loads(C, q); @printf("free-stream loads: CL %.4f CD %.4f\n", L.cl, L.cd)
# a disturbed state for the derivative check
rng = MersenneTwister(1); qp = copy(q)
qp[1, :, :] .*= 1 .+ 1e-3 .* randn(rng, G.NI, G.NJ); qp[2, :, :] .+= 1e-2 * P.U .* randn(rng, G.NI, G.NJ); qp[3, :, :] .+= 1e-2 * P.U .* randn(rng, G.NI, G.NJ)
qp[4, :, :] .= 0.05 .* rand(rng, G.NI, G.NJ); qp[5, :, :] .*= 1 .+ 0.1 .* rand(rng, G.NI, G.NJ); qp[6, :, :] .*= 1 .+ 0.1 .* rand(rng, G.NI, G.NJ)
t0 = time(); J = jacobian(C, qp); @printf("Jacobian %d x %d, %d entries (%.1f per row), %.1f s\n", size(J, 1), size(J, 2), nnz(J), nnz(J) / size(J, 1), time() - t0)
t0 = time(); J = jacobian(C, qp); @printf("second Jacobian %.1f s\n", time() - t0)
dq = randn(rng, size(q)); for m in 1:NQ; dq[m, :, :] .*= (1e-3, P.U, P.U, 1e-2, P.kinf, P.winf)[m]; end
d1 = directional(C, qp, dq); d2 = reshape(J * vec(dq), size(q))
@printf("J v against the dual directional derivative: largest difference %.2e of %.2e\n", maximum(abs, d1 .- d2), maximum(abs, d1))
h = 1e-6; dfd = (residual(C, qp .+ h .* dq) .- residual(C, qp .- h .* dq)) ./ (2h)
@printf("dual against central differences: largest difference %.2e of %.2e\n", maximum(abs, d1 .- dfd), maximum(abs, d1))
