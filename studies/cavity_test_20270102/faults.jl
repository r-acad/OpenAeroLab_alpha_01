# scratch for CAV-1: does a cavity settle on the small mesh of the automatic test, and how long is it?
using Printf, Random
const SOLVER = raw"<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/ht1/solvers/hydrofoil"
include(joinpath(SOLVER, "cav_adjoint.jl"))
foil = joinpath(SOLVER, "data", "naca0012_tmr_sharp.dat")
kv = Dict("mesh" => "marched", "foil" => foil, "nfoil" => ARGS[1], "nwake" => "24", "nnormal" => "40", "far" => "15", "wake_aspect" => "100", "dn1" => "3e-5", "alpha" => "4", "re" => "3e6", "mach" => "0.15",
    "turb" => "sa", "wdiag" => "1", "vortex" => "0.3", "comp_bound" => "1e30", "mix_first" => "0.5", "upw_smooth" => "0.05", "upw_scalar" => "0.005", "src_smooth" => "0.02")
water(sigma) = make_par(; sigma, alpha_deg=4.0, Re=3e6, mach=0.15)
G = mesh_from_keys(kv); foreach(println, apply_options!(kv)); C = Cav(G, water(12.0)); q = freestream(C)
newton!(C, q; steps=80, cfl=10.0, growth=1.5, cflmax=1e8, cflramp=20.0, tol=1e-9, ref=reference(C), tupdate=:log, tlim=3.0, wet=true, verbose=false)
function report(D, p)
    P = D.P; ile = argmin([G.X[i, 1] for i in G.NIW+1:G.NIW+G.NIF+1]) + G.NIW; cols = ile:G.NIW+G.NIF
    v = [maximum(p[4, i, j] > 0 ? void(P, eos(P, p[1, i, j], p[4, i, j])[1], p[4, i, j]) : 0.0 for j in 1:G.NJ) for i in cols]; x = [(G.X[i, 1] + G.X[i+1, 1]) / 2 for i in cols]
    F = functionals(D, p); k = findlast(>(0.1), v); xe = k === nothing ? NaN : k == length(v) ? x[end] : x[k] + (x[k+1] - x[k]) * (v[k] - 0.1) / (v[k] - v[k+1])
    @printf("   C_L %.6f C_D %.7f vapour %.6e, void > 0.1 from %.4f to %.5f (%d cells), largest void %.3f, lowest Cp %.4f\n", F.cl, F.cd, F.vapour, k === nothing ? NaN : x[findfirst(>(0.1), v)], xe, count(>(0.1), v), maximum(v), F.cpmin_hard)
end


# faults.jl: the planted changes of PLAN.md, each settled from the stored flow (results/state.jls); made from the trial
using Serialization
const KEEP = deserialize(joinpath(@__DIR__, "results", "state.jls")).p; const P0 = water(1.30)
par(; kw...) = make_par(; sigma=1.30, alpha_deg=4.0, Re=3e6, mach=0.15, kw...)
function length_(D, p)
    P = D.P; ile = argmin([G.X[i, 1] for i in G.NIW+1:G.NIW+G.NIF+1]) + G.NIW; cols = ile:G.NIW+G.NIF
    v = [maximum(p[4, i, j] > 0 ? void(P, eos(P, p[1, i, j], p[4, i, j])[1], p[4, i, j]) : 0.0 for j in 1:G.NJ) for i in cols]; x = [(G.X[i, 1] + G.X[i+1, 1]) / 2 for i in cols]
    k = findlast(>(0.1), v); k === nothing ? 0.0 : x[k] + (x[k+1] - x[k]) * (v[k] - 0.1) / (v[k] - v[k+1])
end
for (name, kw, smooth, noise) in (("unchanged, disturbed by 0.001", (;), 0.02, 1e-3), ("formed 1.5 times faster", (; cprod=450.0), 0.02, 0.0), ("destroyed 1.5 times faster", (; cdest=7.5), 0.02, 0.0), ("cavitation number 1.29", (; sigma=1.29), 0.02, 0.0), ("density ratio 200", (; ratio=200.0), 0.02, 0.0), ("no smoothing", (;), 0.0, 0.0))
    apply_options!(merge(kv, Dict("src_smooth" => string(smooth)))); D = Cav(G, par(; kw...)); p = copy(KEEP); remap_state!(p, P0, D.P); rng = MersenneTwister(1); noise > 0 && (p .*= 1 .+ noise .* randn(rng, size(p)))
    go(steps, cfl, growth, cflmax, tol) = newton!(D, p; steps, cfl, growth, cflmax, cflramp=1e4, tol, ref=reference(D), tupdate=:log, tlim=3.0, wet=false, trust=:mix, wdiag=true, abound=true, verbose=false)[2]
    t = time(); h = go(150, 100.0, 1.4, 1e4, 1e-5); h = vcat(h, go(60, 1e4, 2.0, 1e8, 1e-9)); F = functionals(D, p); l = length_(D, p)
    miss = [n for (n, a, b, tol) in (("length", l, 0.10824, 0.0010824), ("volume", F.vapour, 3.155156e-5, 3.155e-7), ("lift", F.cl, 0.437203, 2e-4), ("drag", F.cd, 0.0124036, 2e-5)) if !(abs(a - b) <= tol)]; h[end] < 1e-9 || push!(miss, "settled")
    @printf("%-32s %3d steps %4.0f s, residual %.1e: length %.5f, vapour %.5e, lift %.6f, drag %.7f, lowest Cp %.4f; misses: %s\\n", name, length(h), time() - t, h[end], l, F.vapour, F.cl, F.cd, F.cpmin_hard, isempty(miss) ? "none" : join(miss, " ")); flush(stdout)
end
