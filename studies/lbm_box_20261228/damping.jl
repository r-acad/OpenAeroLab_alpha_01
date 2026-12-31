# damping.jl: how fast the scheme itself damps small eddies carried by a stream, by the angle between stream and grid; no wall, no eddy model.
# One wave of a uniform stream: the step is linear, its 19 x 19 matrix is built from the solver's own collide(); the two transverse (eddy) waves are the ones that travel with the stream and carry no density.
using LinearAlgebra, Printf
include("box.jl"); using .LBMBox; const B = LBMBox
const U = 0.07; const ut = 0.004; const H = 20.
function rates(ang, lam, phi, nu)                      # stream at `ang` degrees to the x axis in the x-z plane; wave length lam; phi: angle of the wave from the stream towards the span
    d = (cosd(ang), 0., sind(ang)); k = 2pi/lam .* (cosd(phi)*d[1], sind(phi), cosd(phi)*d[3]); u = U .* d; om = 1/(3nu + .5); z6 = ntuple(_ -> 0., 6); z3 = (0., 0., 0.)
    f0 = B.populations(0., 1., u..., z6, 0.); J = zeros(19, 19); h = 1e-6
    for q in 1:19; a = B.collide(ntuple(i -> f0[i] + (i == q)*h, 19), om, 1., z6, z3)[1]; b = B.collide(ntuple(i -> f0[i] - (i == q)*h, 19), om, 1., z6, z3)[1]; J[:, q] = (collect(a) .- collect(b)) ./ 2h; end
    L = Diagonal([cis(-(k[1]*B.CX[q] + k[2]*B.CY[q] + k[3]*B.CZ[q])) for q in 1:19]); e = eigen(L*J); out = Tuple{Float64,Float64}[]
    for n in 1:19; v = e.vectors[:, n]; m = B.moments(Tuple(v)); mom = [m[2], m[3], m[4]]; nm = norm(mom); drift = abs(rem2pi(angle(e.values[n]) + sum(k .* u), RoundNearest))
        nm > .02norm(v) && abs(m[1]) < .3nm && drift < .15 && push!(out, (-log(abs(e.values[n])), drift)); end
    sort(out)[1:min(2, end)], sum(abs2, k); end
nu = ut*H/1990.6; println("damping over the exact rate nu k^2, given as an extra viscosity in units of (friction speed x cell); the two eddy waves; molecular viscosity here is $(round(nu/ut, digits=4))")
for phi in (0., 45., 90.), lam in (4., 6., 8., 12.); @printf("wave %2.0f deg from the stream, length %4.0f cells: ", phi, lam)
    for ang in (0., 14.036, 26.565, 45.); r, k2 = rates(ang, lam, phi, nu); @printf("  %2.0f deg: %s", ang, join([@sprintf("%.4f", (x[1]/k2 - nu)/ut) for x in r], " ")); end; println(); end
