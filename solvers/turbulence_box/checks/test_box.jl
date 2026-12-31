# test_box.jl [part ...]: checks of box.jl alone on the processor. collision agrees with src/octree_q19 with BOX_ISO=0 (that solver has no correction for streams across the grid);
# in the tilted channel (parts mass, stress) the first wall, box.jl's, breaks down: vbox.jl's took its place. Project: solvers/pbcav_s1030/src/pbcav (KernelAbstractions, CUDA); parts: collision, laminar, mass, stress
using KernelAbstractions, Printf, Random
include(joinpath(@__DIR__, "..", "box.jl")); using .LBMBox; const B = LBMBox; const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SEL = get(ENV, "BOX_WALL", ""); const PARTS = isempty(ARGS) ? ["collision", "laminar", "mass", "stress"] : ARGS; bad = 0; ok(n, c, s) = (println(c ? "pass " : "FAIL ", n, "  ", s); c || (global bad += 1); flush(stdout))
if "collision" in PARTS
    pushfirst!(LOAD_PATH, joinpath(REPO, "src", "octree_q19")); M = Module(:O); Core.eval(M, :(const SRC_OFF = zeros(Int, 8, 19); const SRC_CHILD = zeros(Int, 8, 19))); Base.include(M, joinpath(REPO, "src/octree_q19/src/lattice.jl")); Base.include(M, joinpath(REPO, "src/octree_q19/src/kernel.jl"))
    s = read(joinpath(REPO, "src/octree_q19/src/collision.jl"), String); a = findfirst("\"WALE eddy viscosity", s)[1]; b = findfirst("\"Smagorinsky eddy", s)[1] - 1; Core.eval(M, Meta.parseall(s[a:b])); a = findfirst("\"Vreman eddy", s)[1]; b = findfirst("@inline omega_of", s)[1] - 1; Core.eval(M, Meta.parseall(s[a:b])); a = findfirst("\"The finite-difference second-order", s)[1]; Core.eval(M, Meta.parseall(s[a:end]))
    Random.seed!(3); global n = 0; for T in (Float32, Float64), _ in 1:2000; f = ntuple(i -> T(B.WT[i]*.1*randn()), 19); g = ntuple(_ -> T(.01randn()), 9); F = ntuple(_ -> T(1e-3randn()), 3); om = T(1.9rand() + .05); sg = T(rand([1., .98, 0.])); tau = one(T)/om
        x = B.collide(f, om, sg, B.pfd_of(g, one(T), tau), F); y = Base.invokelatest(M.collide_q19, f, om, sg, Base.invokelatest(M.pi_fd_from_gradient, g, one(T), tau), F, true); (x[1] === y[1] && B.nu_wale(g, T(.5)) === Base.invokelatest(M.nu_wale, g, T(.5)) && B.nu_vreman(g, T(.07)) === Base.invokelatest(M.nu_vreman, g, T(.07))) || (global n += 1); end
    ok("collision and subgrid models equal to src/octree_q19", n == 0, "$n of 4000 random states differ")
end
flat(H) = (x, y, z) -> min(z - 1, 2H + 1 - z)                                   # half-width H cells between z = 1 and z = 2H + 1, one solid layer on each side
tilted(H, m) = (c = 1/sqrt(1 + m^2); (x, y, z) -> (P = 2H/c + 4; d = mod(z - m*x - 2, P)*c; d <= 2H ? min(d, 2H - d) : -min(d - 2H, P*c - d)))
if "laminar" in PARTS
    for T in (Float32,); H = 10; nu = .05; F = 2nu*.05/H^2; s = B.setup(flat(H); nx=4, ny=4, nz=2H+2, nu, F=(F, 0., 0.), wall=:noslip, sgs=:none, csgs=0., mix=0., T); B.step!(s, 12000); v = B.velocity(s)[1, 1, :, 1]; e = maximum(abs(v[k] - F/2nu*(H^2 - (k - 1.5 - H)^2)) for k in 2:2H+1)/(.05); ok("laminar channel, flat walls", e < 5e-3, @sprintf("largest error %.2e of the centre speed", e)); end
end
if "mass" in PARTS || "stress" in PARTS
    for (nm, geo, nx, nz, sh, dir) in (("flat", flat(10), 16, 22, 0, (1., 0., 0.)), ("tilted 1 in 4", tilted(40/sqrt(17), .25), 96, 24, 24, (4/sqrt(17), 0., 1/sqrt(17)))), wall in (:noslip, :slip, :force)
        ut = .004; nm == SEL || SEL == "" || continue; H = nm == "flat" ? 10. : 40/sqrt(17); nu = ut*H/500; F = ut^2/H .* dir; Random.seed!(1); ph = 2pi .* rand(6); u0(x, y, z) = (d = geo(x, y, z); d <= 0 ? (0., 0., 0.) : (U = ut*Float64(B.uplus(d*ut/nu)); U .* dir .+ .006 .* sin(pi*d/2H)^2 .* (sin(2pi*x/16 + ph[1])*cos(2pi*y/16 + ph[2]), cos(2pi*x/16 + ph[3])*sin(4pi*y/16 + ph[4]), sin(4pi*x/16 + ph[5])*sin(2pi*y/16 + ph[6]))))
        P = nm == "flat" ? 0. : 2H*sqrt(1 + 1/16) + 4; nm == "flat" || (nz = 24); abs(P - 24) < .05 || nm == "flat" || println("  period $P against 24")
        s = B.setup(geo; nx, ny=16, nz, sh, nu, F, wall, sample=2.5, tf=1/200, sgs=:wale, csgs=.5, mix=wall == :noslip ? 0. : 2., u0); area = nm == "flat" ? 2*nx*16 : 2*nx*16*sqrt(17)/4; a0 = sum(Array(s.wn)[5, :]); m0 = B.mass(s); t = @elapsed B.step!(s, 10000); m1 = B.mass(s); v = B.velocity(s); vm = maximum(abs, v)
        fl = Array(s.flag) .!= 0; along = sum(sum(v[:, :, :, d][:][fl]) * dir[d] for d in 1:3)/count(fl); across = maximum(abs.(v[:, :, :, 1] .* -dir[3] .+ v[:, :, :, 3] .* dir[1])); wm = Array(s.wm); tau = sum(sum(wm[d, :])*dir[d] for d in 1:3)/area; ute = Array(s.wut)
        "mass" in PARTS && ok("mass, $nm, $wall", abs(m1/m0 - 1) < 1.5e-5 && isfinite(vm), @sprintf("change %.1e in 10000 steps; largest speed %.4f, across the channel %.4f, mean along %.2f ut; %.0f s", m1/m0 - 1, vm, across, along/ut, t))
        "stress" in PARTS && @printf("     friction over the driving force %.3f; mean modelled friction velocity %.3f of the nominal; links' area over the wall's %.4f\n", tau/(ut^2), sum(ute)/length(ute)/ut, a0/area)
    end
end
println(bad == 0 ? "all pass" : "$bad failed"); exit(bad == 0 ? 0 : 1)
