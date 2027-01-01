# test_patch.jl <part>: rules P1 to P3 of README.md (30 December 2026) on the processor, 64 bits. Parts: uniform, shear, vortex
include(joinpath(@__DIR__, "..", "hbox.jl")); using .HBox; include(joinpath(@__DIR__, "..", "patch.jl")); using .Patches, Printf, KernelAbstractions; const PT = Patches; const B = HBox.VBox.LBMBox
flat(nx, ny, nz; nu, u2, kw...) = HBox.setup(; nx, ny, nz, zl=fill(2., nx + 1), zu=fill(nz - 2., nx + 1), nu, friction=(false, false), sgs=:none, mix=0., u2, T=Float64, kw...)
"Box with a patch over the columns i1 to i2 up to layer k2."
function pair(nx, ny, nz, i1, i2, k2; nu, u2); L = PT.first_level(flat(nx, ny, nz; nu, u2)); PT.add!(L, i1, i2, k2, x -> 2.; u2, friction=(false, false), sgs=:none, mix=0.); PT.start!(L); L; end
vel(s, d) = reshape(Array(s.ua), Int(s.p.nx), Int(s.p.ny), Int(s.p.nz), 4)[:, :, :, d]
function uniform()
    U = (.08, .03, 0.); u2(x, z) = (U..., 0.); L = pair(32, 6, 20, 9, 22, 11; nu=.01, u2); PT.steps!(L, 200); worst = 0.
    for l in L, d in 1:3; v = vel(l.s, d); for k in axes(v, 3), i in axes(v, 1); l.s.vol[i, k] > 0 && (worst = max(worst, maximum(abs, v[i, :, k] .- U[d]))); end; end
    @printf("P1 uniform oblique stream after 200 steps: largest departure %.1e  %s\n", worst, worst < 1e-12 ? "MET" : "MISSED")
    u3(x, z) = (.05 + .02sin(2pi*x/32), .02cos(2pi*x/32), .01sin(2pi*x/16)*sin(pi*(z - 2)/16), .01); s = flat(32, 6, 20; nu=.01, u2=u3); HBox.step!(s, 20); e = 0.; f = s.fa
    for k in 1:20, j in 1:6, i in 1:32; s.vol[i, k] > 0 || continue; c = i + 32*(j - 1 + 6*(k - 1)); a = PT.ten(f, c, s.N); o = B.populations(a[1], 1 + a[1], a[2], a[3], a[4], a[5:10], 1.); e = max(e, maximum(abs(o[q] - f[c + s.N*(q - 1)]) for q in 1:19)); end
    @printf("P1 populations rebuilt from ten moments: largest difference %.1e  %s\n", e, e < 1e-13 ? "MET" : "MISSED")
    # a patch that begins and ends as close to the ends of the patch around it as it may, in a stream that quickens along the box: after a step its outer columns must hold the stream of their own place
    u4(x, z) = (.08x/40, 0., 0., 0.); L = pair(40, 6, 24, 6, 34, 14; nu=.01, u2=u4); m = Int(L[2].s.p.nx); PT.add!(L, 3, m - 2, 12, x -> L[2].s.zl[1]; u2=(x, z) -> u4(L[2].i0 + x/2, z), friction=(false, false), sgs=:none, mix=0.); PT.start!(L); PT.steps!(L, 1); v = vel(L[3].s, 1); q = Int(L[3].s.p.nx); worst = 0.
    for i in (1, 2, q - 1, q), k in 8:12; worst = max(worst, maximum(abs, v[i, :, k] .- .08*(L[2].i0 + L[3].i0/2 + (i - .5)/4)/40)/.08); end; @printf("P7 patch at the edge of a patch, after one step: outer columns off by %.4f of the stream  %s\n", worst, worst < .005 ? "MET" : "MISSED")
end
function shear()
    nz = 36; H = nz - 4.; k = pi/H; A = .02; nu = .02; prof(z) = A*cos(k*(z - 2)); u2(x, z) = (prof(z), 0., 0., 0.); n = round(Int, .7/(nu*k^2)); s = flat(24, 4, nz; nu, u2); HBox.step!(s, n)
    amp(l, X) = (v = vel(l, 1); a = 0.; b = 0.; for q in axes(v, 3), i in X; l.vol[i, q] > 0 || continue; c = cos(k*((q - .5)/(size(v, 3) == nz ? 1 : 2) - (size(v, 3) == nz ? 2 : 1))); a += v[i, 2, q]*c; b += c^2; end; a/b)
    L = pair(24, 4, nz, 7, 18, 16; nu, u2); PT.steps!(L, n); want = A*exp(-nu*k^2*n); worst = 0.
    for (l, z0, w) in ((L[1].s, 2., 1.), (L[2].s, 2. - L[2].k0, 2.)), q in 1:Int(l.p.nz), i in 1:Int(l.p.nx); l.vol[i, q] > 0 || continue; worst = max(worst, abs(vel(l, 1)[i, 2, q] - want*cos(k*((q - .5)/w - z0)))/want); end
    @printf("P2 shear wave after %d steps: height over the exact one %.5f (box alone %.5f), largest departure of the profile %.4f of the height  %s\n", n, amp(L[1].s, 1:24)/want, amp(s, 1:24)/want, worst, abs(amp(L[1].s, 1:24)/want - 1) < .005 && worst < .005 ? "MET" : "MISSED")
end
function vortex()
    nx = 96; nz = 52; ny = 4; U = .08; R = 6.; G = .3U; x0 = 20.; z0 = 26.; nu = 1e-3; n = round(Int, 56/U)
    # a vortex with no net turning (speed G r/R exp((1 - r^2/R^2)/2)); its pressure -(1/2) G^2 exp(1 - r^2/R^2), density 3 p
    function f(x, z); u = U; w = 0.; for m in -1:1; dx = x - x0 - m*nx; dz = z - z0; e = G/R*exp((1 - (dx^2 + dz^2)/R^2)/2); u += e*dz; w -= e*dx; end; (u, 0., w, 0.); end
    s = flat(nx, ny, nz; nu, u2=f); F = HBox.setup(; nx=2nx, ny=4, nz=2nz, zl=fill(4., 2nx + 1), zu=fill(2nz - 4., 2nx + 1), nu=2nu, friction=(false, false), sgs=:none, mix=0., u2=(x, z) -> f(x/2, z/2), T=Float64); L = pair(nx, ny, nz, 33, 64, 36; nu, u2=f)
    m0 = HBox.mass(L[1].s); t = (Threads.@spawn(HBox.step!(s, n)), Threads.@spawn(HBox.step!(F, 2n)), Threads.@spawn(PT.steps!(L, n))); foreach(wait, t)
    a = vel(F, 3); ref = [(a[2i-1, 2, 2k-1] + a[2i, 2, 2k-1] + a[2i-1, 2, 2k] + a[2i, 2, 2k])/4 for i in 1:nx, k in 1:nz]; err(l) = (v = vel(l, 3)[:, 2, :]; sqrt(sum(abs2, v .- ref)/sum(abs2, ref))); e0 = err(s); e1 = err(L[1].s); dm = HBox.mass(L[1].s)/m0 - 1
    @printf("P3 vortex through the patch, %d steps: error beside the fine box %.4f, coarse box alone %.4f; mass changed by %.1e  %s\n", n, e1, e0, dm, e1 <= e0 && abs(dm) < 1e-5 ? "MET" : "MISSED")
end
Dict("uniform" => uniform, "shear" => shear, "vortex" => vortex)[ARGS[1]]()
