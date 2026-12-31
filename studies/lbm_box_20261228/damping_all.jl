# damping_all.jl: damping.jl for eddy waves in every direction: k = 2pi/length (cos b cos a along the stream, cos b sin a across the span, sin b away from the wall). Extra viscosity of the more damped eddy wave in friction speeds x cell.
using LinearAlgebra, Printf, Statistics
include("box.jl"); using .LBMBox; const B = LBMBox; const C = [(B.CX[q], B.CY[q], B.CZ[q]) for q in 1:19]; const Z6 = ntuple(_ -> 0., 6)
function jac(u, om); f0 = collect(B.populations(0., 1., u..., Z6, 0.)); J = zeros(19, 19); h = 1e-6
    for q in 1:19; g = copy(f0); g[q] += h; a = collect(B.collide(Tuple(g), om, 1., Z6, (0., 0., 0.))[1]); g[q] -= 2h; J[:, q] = (a .- collect(B.collide(Tuple(g), om, 1., Z6, (0., 0., 0.))[1])) ./ 2h; end; J; end
function eddy(J, u, k); e = eigen(Diagonal([cis(-sum(k .* c)) for c in C])*J); out = Float64[]
    for m in 1:19; v = e.vectors[:, m]; mo = [sum(v[q]*C[q][x] for q in 1:19) for x in 1:3]; nm = norm(mo); dr = abs(rem2pi(angle(e.values[m]) + sum(k .* u), RoundNearest)); nm > .05norm(v) && abs(sum(v)) < .3nm && dr < .2 && push!(out, -log(abs(e.values[m]))); end
    isempty(out) ? NaN : maximum(sort(out)[1:min(2, end)])/sum(abs2, k); end
c = cosd(45); GEO = (("flat", (1., 0., 0.), (0., 1., 0.), (0., 0., 1.)), ("27 climbing", (cosd(26.565), 0., sind(26.565)), (0., 1., 0.), (-sind(26.565), 0., cosd(26.565))), ("27 along", (0., 1., 0.), (cosd(26.565), 0., sind(26.565)), (-sind(26.565), 0., cosd(26.565))), ("45 climbing", (c, 0., c), (0., 1., 0.), (-c, 0., c)), ("45 along", (0., 1., 0.), (c, 0., c), (-c, 0., c)))
for lam in (5., 7.), ut in (.002, .004, .008); nu = ut*20/1990.6; om = 1/(3nu + .5); println("length $lam cells, friction speed $ut")
    for (nm, s, y, n) in GEO; u = 17.5ut .* s; J = jac(u, om); V = Float64[]; W = Float64[]; pk = (0., 0., 0.)
        for b in -75:15:75, a in 0:15:165; k = 2pi/lam .* (cosd(b)*cosd(a) .* s .+ cosd(b)*sind(a) .* y .+ sind(b) .* n); x = (eddy(J, u, k) - nu)/ut; isnan(x) && continue; push!(V, x); push!(W, cosd(b)); x > pk[1] && (pk = (x, a, b)); end
        @printf("   %-12s mean over all directions %.3f, median %.3f, largest %.3f (at %d deg to the span, %d deg from the wall)\n", nm, sum(V .* W)/sum(W), median(V), pk...); end; end
