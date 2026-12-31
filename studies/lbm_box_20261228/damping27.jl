# damping27.jl: the reading of damping.jl for other grids of directions and speeds: the solver's 19 directions, and 27 directions with the same kind of rebuilt collision (second moments kept, all higher ones from the recursion).
using LinearAlgebra, Printf
include("box.jl"); using .LBMBox; const B = LBMBox
const C27 = [(a, b, c) for a in -1:1 for b in -1:1 for c in -1:1]; w1(c) = c == 0 ? 2/3 : 1/6; const W27 = [w1(c[1])*w1(c[2])*w1(c[3]) for c in C27]
he(n, c) = n == 0 ? 1. : n == 1 ? Float64(c) : c^2 - 1/3; const NH = (1., 1/3, 2/9); const IX = [(m, n, l) for m in 0:2 for n in 0:2 for l in 0:2]
const HM = [he(m[1], c[1])*he(m[2], c[2])*he(m[3], c[3])/(NH[m[1]+1]*NH[m[2]+1]*NH[m[3]+1]) for c in C27, m in IX]
const PA = ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))
function coll27(f, om; maxorder=6)
    r = sum(f); u = ntuple(d -> sum(f[q]*C27[q][d] for q in 1:27)/r, 3); P = [sum(f[q]*(C27[q][a]*C27[q][b] - (a == b)/3) for q in 1:27) - r*u[a]*u[b] for (a, b) in PA]
    a = map(IX) do m; o = sum(m); o > maxorder && return 0.; idx = vcat(fill(1, m[1]), fill(2, m[2]), fill(3, m[3])); e = r*prod(u[i] for i in idx; init=1.); s = 0.
        for i in 1:o, j in i+1:o; k = findfirst(==((idx[i], idx[j])), PA); s += P[k]*prod(u[idx[n]] for n in 1:o if n != i && n != j; init=1.); end; e + (1 - om)*s; end
    W27 .* (HM*a); end
coll19(f, om) = collect(B.collide(Tuple(f), om, 1., ntuple(_ -> 0., 6), (0., 0., 0.))[1])
function rates(lat, ang, lam, phi, nu, U)
    d = (cosd(ang), 0., sind(ang)); k = 2pi/lam .* (cosd(phi)*d[1], sind(phi), cosd(phi)*d[3]); u = U .* d; om = 1/(3nu + .5); h = 1e-6
    if lat == 19; C = [(B.CX[q], B.CY[q], B.CZ[q]) for q in 1:19]; co = f -> coll19(f, om); f0 = collect(B.populations(0., 1., u..., ntuple(_ -> 0., 6), 0.))
    else; C = C27; co = f -> coll27(f, om; maxorder=lat == 27 ? 6 : 3); f0 = W27 .* (HM*[prod(u[i]^m[i] for i in 1:3) for m in IX]); end
    n = length(C); J = zeros(n, n); for q in 1:n; g = copy(f0); g[q] += h; a = co(g); g[q] -= 2h; J[:, q] = (a .- co(g)) ./ 2h; end
    e = eigen(Diagonal([cis(-sum(k .* c)) for c in C])*J); out = Float64[]
    for m in 1:n; v = e.vectors[:, m]; mom = [sum(v[q]*C[q][x] for q in 1:n) for x in 1:3]; nm = norm(mom); drift = abs(rem2pi(angle(e.values[m]) + sum(k .* u), RoundNearest)); nm > .02norm(v) && abs(sum(v)) < .3nm && drift < .15 && push!(out, -log(abs(e.values[m]))); end
    isempty(out) ? NaN : maximum(sort(out)[1:min(2, end)])/sum(abs2, k); end
println("extra viscosity of the more damped eddy wave, wave at 45 deg from the stream, in units of friction speed x cell; the stream moves 17.5 friction speeds")
for ut in (.002, .004, .008), lam in (4., 6., 8.); nu = ut*20/1990.6; @printf("friction speed %.3f, length %1.0f: ", ut, lam)
    for (l, nm) in ((19, "19 directions"), (27, "27 directions")); @printf("  %s", nm); for a in (0., 14.036, 26.565, 45.); @printf(" %7.4f", (rates(l, a, lam, 45., nu, 17.5ut) - nu)/ut); end; end; println(); end
println("the same, wave along the stream"); for lam in (4., 6., 8.); ut = .004; nu = ut*20/1990.6; @printf("friction speed %.3f, length %1.0f: ", ut, lam)
    for (l, nm) in ((19, "19 directions"), (27, "27 directions")); @printf("  %s", nm); for a in (0., 14.036, 26.565, 45.); @printf(" %7.4f", (rates(l, a, lam, 0., nu, 17.5ut) - nu)/ut); end; end; println(); end
