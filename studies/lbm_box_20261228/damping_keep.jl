# damping_keep.jl: can the scheme damp short eddies less? The rebuilt collision throws away what the 19 populations hold beyond the second moments (and what follows from them). Here a share of that rest is kept: ke of its even part, ko of its odd part (0, 0 = the present scheme).
# Read: extra viscosity of the more damped eddy wave (friction speeds x cell) at each angle, and the largest growth per step over a grid of waves in all directions (above 1 + 1e-6: unstable).
using LinearAlgebra, Printf
include("box.jl"); using .LBMBox; const B = LBMBox
const C = [(B.CX[q], B.CY[q], B.CZ[q]) for q in 1:19]; const Z6 = ntuple(_ -> 0., 6); const ut = .004; const nu0 = ut*20/1990.6
function col(f, om, ke, ko)
    drho, mx, my, mz, P = B.moments(f); r = drho + 1; ux, uy, uz = mx/r, my/r, mz/r; pn = B.pineq(drho, r, ux, uy, uz, P); out = collect(B.populations(drho, r, ux, uy, uz, pn, 1 - om)); full = B.populations(drho, r, ux, uy, uz, pn, 1.)
    g = collect(f) .- collect(full); for q in 1:19; o = B.OPP[q]; out[q] += ke*.5*(g[q] + g[o]) + ko*.5*(g[q] - g[o]); end; out; end
function jac(ang, U, nu, ke, ko); d = (cosd(ang), 0., sind(ang)); u = U .* d; om = 1/(3nu + .5); f0 = collect(B.populations(0., 1., u..., Z6, 0.)); J = zeros(19, 19); h = 1e-6
    for q in 1:19; g = copy(f0); g[q] += h; a = col(Tuple(g), om, ke, ko); g[q] -= 2h; J[:, q] = (a .- col(Tuple(g), om, ke, ko)) ./ 2h; end; J, d, u; end
ph(k) = Diagonal([cis(-sum(k .* c)) for c in C])
function eddy(J, d, u, lam, phi, nu); k = 2pi/lam .* (cosd(phi)*d[1], sind(phi), cosd(phi)*d[3]); e = eigen(ph(k)*J); out = Float64[]
    for m in 1:19; v = e.vectors[:, m]; mo = [sum(v[q]*C[q][x] for q in 1:19) for x in 1:3]; nm = norm(mo); dr = abs(rem2pi(angle(e.values[m]) + sum(k .* u), RoundNearest)); nm > .05norm(v) && abs(sum(v)) < .3nm && dr < .15 && push!(out, -log(abs(e.values[m]))); end
    isempty(out) ? NaN : (maximum(sort(out)[1:min(2, end)])/sum(abs2, k) - nu)/ut; end
grow(J) = maximum(maximum(abs, eigvals(ph((a, b, c))*J)) for a in range(-pi, pi, 13), b in range(0, pi, 7), c in range(-pi, pi, 13))
const AN = (0., 26.565, 45.)
for (ke, ko) in ((0., 0.), (0., .5), (0., .8), (0., .95), (0., -.5), (0., -.9), (.5, 0.), (-.5, 0.), (-.9, 0.), (.5, .5), (-.5, -.5), (-.9, -.9), (-.5, .5), (-.9, .9), (.9, -.9))
    Js = [jac(a, .07, nu0, ke, ko) for a in AN]; @printf("keep even %+.2f odd %+.2f: ", ke, ko); for lam in (4., 6.), phi in (0., 45.); @printf(" | %1.0f cells, %2.0f deg:", lam, phi); for J in Js; @printf(" %.3f", eddy(J..., lam, phi, nu0)); end; end
    @printf(" | growth per step %s\n", join([@sprintf("%.1e", grow(J[1]) - 1) for J in Js], " ")); end
