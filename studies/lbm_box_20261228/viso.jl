# viso.jl: moments of the equilibrium with and without the correction, against Maxwell's to second order in the speed; and dfq against differences
using KernelAbstractions; include("vbox.jl"); using .VBox; B = VBox; u = (.05, -.03, .08); r = 1.02; f = B.populations(r - 1, r, u..., ntuple(_ -> 0., 6), 0.); C = (B.CX, B.CY, B.CZ); w = B.WT; F = [f[q] + w[q] for q in 1:19]
M(g) = sum(F[q]*g(q) for q in 1:19); d(a, b) = a == b; println("mass ", M(q -> 1) - r); for a in 1:3; println("momentum ", M(q -> C[a][q]) - r*u[a]); end
println("second: ", maximum(abs(M(q -> C[a][q]*C[b][q]) - r*(d(a, b)/3 + u[a]*u[b])) for a in 1:3, b in 1:3)); println("third (xxy...): ", maximum(abs(M(q -> C[a][q]^2*C[b][q]) - r*u[b]/3) for a in 1:3, b in 1:3 if a != b))
for (a, b) in ((1, 2), (1, 3), (2, 3)); println("fourth $a$a$b$b: ", M(q -> C[a][q]^2*C[b][q]^2) - r*(1/9 + (u[a]^2 + u[b]^2)/3)); end
h = 1e-6; e = (.3, -.2, .5); g(s) = B.populations(0., 1., (u .+ s*h .* e)..., ntuple(_ -> 0., 6), 0.); a = g(1); b = g(-1); println("dfq: ", maximum(abs((a[q] - b[q])/2h - B.dfq(q, u, e, Float64)) for q in 2:19))
