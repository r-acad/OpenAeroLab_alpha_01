# Is the difference between the session's Float64 analysis and XFOIL's single-precision one round-off? XFOIL's speeds and constant
# are put into the session's own Float64 stream-function equations: a formula difference would leave residuals far above 1e-6.
using JXfoil, Printf, LinearAlgebra
const J = JXfoil
R = ARGS[1]
for (sec, dum, al) in (("n66.dat", "x_n66_a2_analysis.dum", 2.0), ("n4412jx.dat", "t0.dum", 2.0))
    L = readlines(joinpath(R, "qdes", dum)); h = parse.(Float64, split(L[1])); v = [parse.(Float64, split(l)) for l in L[2:end]]
    g0 = [r[4] for r in v]; n = length(g0); psio0 = h[2]
    af = J.load_airfoil(joinpath(R, "sections", sec)); m = J.mixed_inverse(af; alpha = al)
    nx, ny, _, _ = J._ncalc(m.x, m.y, m.s); te = J._mi_te(m.x, m.y, m.xp, m.yp, m.chord); seps = (m.s[n] - m.s[1]) * 1e-5
    dzdg = zeros(n); dzdn = zeros(n); dqdg = zeros(n); zq = zeros(4); qf = zeros(n, 4)
    res(g, p0) = [J._mi_psilin!(dzdg, dzdn, dqdg, zq, i, m.x[i], m.y[i], nx[i], ny[i], m.x, m.y, nx, ny, g, qf, te, seps, m.alpha; geolin = false)[1] - p0 for i in 1:n]
    rx = res(g0, psio0); rj = res(m.gam, m.psio)
    @printf("%-12s stream-function residual of XFOIL's solution in the Float64 equations: largest %.2e (node %d), rms %.2e; of the session's own: %.1e; Kutta: XFOIL %.1e, session %.1e\n",
            sec, findmax(abs.(rx))..., sqrt(sum(abs2, rx) / n), maximum(abs.(rj[1:(te.sharp ? n - 1 : n)])), abs(g0[1] + g0[n]), abs(m.gam[1] + m.gam[n]))
    @printf("             speeds differ by up to %.1e; the psi values are of order %.2f, single precision resolves them to about %.0e\n", maximum(abs.(m.gam .- g0)), abs(psio0), eps(Float32) * abs(psio0) * 4)
end
