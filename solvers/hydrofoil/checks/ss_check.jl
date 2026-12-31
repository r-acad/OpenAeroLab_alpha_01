# Checks of the port's Schnerr-Sauer source (3 Dec 2026, cross-transfer plan item F1; cav_lin.jl SS_ON, ss_rate):
#  1. S = Da/Dt against version 1's `_ss_terms` (src/cavitation/cmesh_cav_species.jl, its S output, copied verbatim below) at
#     random compositions and pressures on both sides of p_v;
#  2. the dual-number derivatives of S in a and p against central differences;
#  3. at a saved cavitating state with source=ss, the exact Jacobian's product J v against central differences of the residual
#     along random directions scaled to the unknowns (the residual's switches can spoil a few cells; reported as quantiles).
#   julia --startup-file=no --threads=4 --project=src ss_check.jl <tag> ss_chord=<m> [key=value ...]
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
using Random; Random.seed!(11)
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P)
CONTROL = get(kv, "control", "0") == "1"        # control=1: the same product check with the state's own (Merkle) source, checks 1-2 skipped
foreach(println, apply_options!(merge(saved_options(S), filter(p -> p[1] != "control", kv), CONTROL ? Dict{String,String}() : Dict("source" => "ss"))))
# version 1's function, verbatim (cmesh_cav_species.jl, 10 Oct 2026)
@inline function _ss_terms(a,p,pv,rl,rv,rs,pa,c3,an)
    w=one(a)-a; aa=a+an
    R3=c3*cbrt(w/aa)                              # 3/R(a)
    d=pv-p; ad=abs(d); e=oftype(pv,0.01)*pv; de=ad+e
    C=sqrt(2/(3*rl))
    V=C*d/sqrt(de)                                # signed Rayleigh wall speed: > 0 grows, < 0 collapses
    dV=C*(ad+2*e)/(2*de*sqrt(de))                 # dV/dd > 0
    Kv=aa*w*R3; Kc=a*w*R3
    K,dK=d>0 ? (Kv,R3*((2*w-4*aa)/3)) : (Kc,R3*(w-a*w/(3*aa)-4*a/3))
    S=K*V
    Kfb=d==0 ? max(Kv,Kc) : K
    rate=abs(dK)*abs(V)+abs(pa)*Kfb*dV+2*(rl-rv)/rs*abs(S)
    (S,rate)
end
quantile_(e, f) = sort(e)[clamp(round(Int, f * length(e)), 1, length(e))]
if !CONTROL
worst = 0.0
for k in 1:2000
    a = rand() < 0.2 ? 0.0 : 10.0^(-6 * rand()); p = P.pv * (1 + 0.5 * randn())
    s1 = ss_rate(P, a, p); s0 = _ss_terms(a, p, P.pv, P.rl, P.rv, 1.0, 0.0, SS_C3[], SS_AN[])[1]
    global worst = max(worst, abs(s1 - s0) / max(abs(s0), 1e-300))
end
@printf("1. S against version 1's _ss_terms at 2000 points (a in [1e-6, 1] or 0, p within about +-50 %% of p_v): largest relative difference %.1e\n", worst)
ea = 0.0; ep = 0.0
for k in 1:2000
    a = 10.0^(-5 * rand()) * 0.9; p = P.pv * (1 + (rand() < 0.5 ? -1 : 1) * (0.02 + 0.5 * rand()))
    da = ss_rate(P, Dn(a, 1.0), p).d; dp = ss_rate(P, a, Dn(p, 1.0)).d
    ha = 1e-6 * a; hp = 1e-7 * P.pv
    fa = (ss_rate(P, a + ha, p) - ss_rate(P, a - ha, p)) / (2ha); fp = (ss_rate(P, a, p + hp) - ss_rate(P, a, p - hp)) / (2hp)
    global ea = max(ea, abs(da - fa) / max(abs(fa), 1e-300)); global ep = max(ep, abs(dp - fp) / max(abs(fp), 1e-300))
end
@printf("2. dual derivatives against central differences at 2000 points (|p - p_v| at least 2 %% of p_v): largest relative difference dS/da %.1e, dS/dp %.1e\n", ea, ep)
end
q = S.q; R0 = residual(C, q); J = jacobian(C, q); n = length(q)
scl = [maximum(abs.(view(q, v, :, :))) for v in 1:NQ]
for t in 1:3
    v = zeros(size(q)); for j in axes(q, 3), i in axes(q, 2), m in 1:NQ; v[m, i, j] = scl[m] * randn(); end
    v[4, :, :] .*= (q[4, :, :] .> 1e-8)                             # composition moved only where there is vapour (the bounds)
    h = 1e-7; Rp = residual(C, q .+ h .* v); Rm = residual(C, q .- h .* v)
    fd = vec(Rp .- Rm) ./ (2h); jv = J * vec(v)
    e = abs.(jv .- fd) ./ (abs.(fd) .+ 1e-6 * maximum(abs.(fd)))
    @printf("3. J v against central differences, direction %d: relative error quantiles 50 %% %.1e, 99 %% %.1e, 99.9 %% %.1e, largest %.1e; |J v - fd| / |fd| %.1e\n",
        t, quantile_(e, 0.5), quantile_(e, 0.99), quantile_(e, 0.999), maximum(e), norm(jv .- fd) / norm(fd))
end
