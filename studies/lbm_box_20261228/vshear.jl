# vshear.jl: exact test of the wall at any angle: walls that pull with a given stress +-nu G make the speed grow linearly between them; the error is the calculated speed less the straight line, in units of G x 1 cell. [sw]
using KernelAbstractions, Printf; include("vbox.jl"); using .VBox; const T = Float64
geo(S, off; H0=6, nx=S == 0 ? 8 : 16) = (c = 1/sqrt(1 + S^2); nz = round(Int, 2H0/c) + 4; (((2. + off, S, 1), (nz - 2. + off, S, -1)), (nx=nx, ny=4, nz=nz, sh=mod(round(Int, nx*S), nz)), (c, 0., c*S)))
for sw in parse.(Float64, split(get(ARGS, 1, "0,1"), ",")), S in (0., .25, .5, 1.), off in (0., .23, .5)
    w, g, t = geo(S, off); G = 2e-3; nu = .1; a = w[1][1]; co = t[1]; W = (w[2][1] - a)*co; low(x, z) = mod(z - S*x - a + 2, g.nz) - 2; d(x, z) = low(x, z)*co
    s = VBox.setup(w; g..., nu, sgs=:none, mix=0., sw, stress=(nu*G, -nu*G), u0=(x, y, z) -> (.02 + G*(d(x, z) - W/2)) .* t, T); VBox.step!(s, 4000); u = Array(s.ua); N = s.N
    D = zeros(N); for k in 1:g.nz, j in 1:g.ny, i in 1:g.nx; c = i + g.nx*(j - 1 + g.ny*(k - 1)); s.vol[c] > 0 || continue; D[c] = low(i - .5, k - .5)*co < W/2 ? s.dist[c] : W - s.dist[c]; end
    I = findall(>(0), s.vol); us = [u[c]*t[1] + u[c+2N]*t[3] for c in I]; un = [u[c+2N]*t[1] - u[c]*t[3] for c in I]; e = us .- G .* D[I]; e .-= sum(e .* s.vol[I])/sum(s.vol[I]); e ./= G; b = [c for c in eachindex(I) if min(D[I[c]], W - D[I[c]]) > 3]
    @printf("sw %.0f slope %.2f off %.2f: error along the stream: largest %.1e, beyond 3 cells from the wall %.1e; across it %.1e; momentum %.1e\n", sw, S, off, maximum(abs, e), maximum(abs, e[b]), maximum(abs, un)/G, sum(us .* s.vol[I])/sum(s.vol[I])/.02 - 1); flush(stdout); end
