# test_wall.jl [part ...]: cases with a known answer for what the other checks do not reach: the wall, the ends of a box, the tops of patches, a driving force, the inflow, the friction laws. On the processor, 64 bits. Without a part: all.
# Parts: mirror, tops, force, friction, tilted, parabola, eddies, wave, streams, law, means, extra, across, mixing
include(joinpath(@__DIR__, "..", "hbox.jl")); using .HBox; include(joinpath(@__DIR__, "..", "patch.jl")); using .Patches; include(joinpath(@__DIR__, "..", "inflow.jl")); include(joinpath(@__DIR__, "..", "law.jl"))
using Printf, Random, KernelAbstractions; const PT = Patches; const VB = HBox.VBox; const B = VB.LBMBox
vel(s, d) = reshape(Array(s.ua), Int(s.p.nx), Int(s.p.ny), Int(s.p.nz), 4)[:, :, :, d]
const BARE = (friction=(false, false), sgs=:none, mix=0., T=Float64); level(nx, a, b) = (zl=fill(float(a), nx + 1), zu=fill(float(b), nx + 1))
say(ok, text) = (println(text, "  ", ok ? "MET" : "MISSED"); flush(stdout))

"A stream that changes along the box only, between two level walls without friction: such walls are mirrors, so nothing may depend on the height."
function mirror()
    U = .08; nx = 60; f(x, z) = (U*(1 - .6*(1 - cos(pi*clamp(x/nx, 0, 1)))/2), 0., 0., 0.); apart(s, K) = (v = vel(s, 1); m = K[end]; maximum(abs(v[i, 2, k] - v[i, 2, m]) for i in axes(v, 1), k in K)/U)
    s = HBox.setup(; nx, ny=4, nz=24, level(nx, 2, 22)..., nu=1e-3, u2=f, ends=true, um=fill(U, 24), nup=1, BARE...); HBox.step!(s, 20); e = max(apart(s, 3:12), apart(s, 22:-1:12)); say(e < 5e-4, @sprintf("P8 stream that slows down between mirror walls, 20 steps: speed differs over the height by %.1e of the stream", e))
    L = PT.first_level(HBox.setup(; nx, ny=4, nz=24, level(nx, 2, 22)..., nu=1e-3, u2=f, BARE...)); PT.add!(L, 12, 48, 12, x -> 2.; u2=f, friction=(false, false), sgs=:none, mix=0.); PT.start!(L); PT.steps!(L, 1); k0 = findfirst(>(0), L[2].s.vol[1, :]); e = apart(L[2].s, k0:k0+6)
    say(e < 1e-4, @sprintf("P8 the same in a patch, one step: %.1e of the stream", e))
end
"An even stream straight up through the tops of a patch and of a patch inside it that reaches as high as it may."
function tops()
    W = .02; f(x, z) = (0., 0., W, 0.); kw = (friction=(false, false), sgs=:none, mix=0.); L() = (l = PT.first_level(HBox.setup(; nx=40, ny=4, nz=44, level(40, 2, 42)..., nu=.01, u2=f, BARE...)); PT.add!(l, 6, 34, 22, x -> 2.; u2=f, kw...); l)
    l = L(); k2 = Int(l[2].s.p.nz) - 4; PT.add!(l, 20, 50, k2, x -> l[2].s.zl[1]; u2=f, kw...); PT.start!(l); e = Float64[]
    for n in (1, 11); PT.steps!(l, n); push!(e, maximum(maximum(abs, vel(a.s, 3)[Int(a.s.p.nx) ÷ 2, :, Int(a.s.p.nz)-7:Int(a.s.p.nz)-2] ./ W .- 1) for a in l[2:3])); end
    l2 = L(); refused = try PT.add!(l2, 20, 50, k2 + 1, x -> l2[2].s.zl[1]; u2=f, kw...); false; catch err; occursin("own top", sprint(showerror, err)); end
    say(maximum(e) < 1e-4 && refused, @sprintf("P9 stream up through two patch tops: speed off by %.1e after one step, %.1e after 12; one layer higher is %s", e..., refused ? "refused" : "ACCEPTED"))
end
"Fluid at rest under an even force: after n steps the particles of box and patch move at n times the force of a step."
function force()
    F = 1e-5; f(x, z) = (0., 0., 0., 0.); L = PT.first_level(HBox.setup(; nx=40, ny=4, nz=30, level(40, 2, 28)..., nu=.01, u2=f, F=(F, 0., F/2), BARE...)); PT.add!(L, 12, 28, 16, x -> 2.; u2=f, friction=(false, false), sgs=:none, mix=0.); PT.start!(L); PT.steps!(L, 4); e = 0.
    for l in L; s = l.s; for i in (Int(s.p.nx) ÷ 2, Int(s.p.nx) ÷ 2 + 1); c = i + Int(s.p.nx)*(1 + Int(s.p.ny)*(Int(s.p.nz) ÷ 2 - 1)); a = PT.ten(s.fa, c, s.N); e = max(e, abs(a[2]/4F - 1)); end; end
    say(e < 1e-6, @sprintf("P10 even force, box and patch after 4 steps: speed off by %.1e of itself", e))
end
"Friction speed of the wall law u/ut = ln(1 + 0.4 y+)/0.4 + 7.8 (1 - exp(-y+/11) - y+/11 exp(-0.33 y+)), by halving."
function lawof(u, y, nu); a = 1e-8; b = u; for _ in 1:200; m = (a + b)/2; p = y*m/nu; (m*(log(1 + .4p)/.4 + 7.8*(1 - exp(-p/11) - p/11*exp(-.33p))) < u ? (a = m) : (b = m)); end; (a + b)/2; end
"The momentum an even stream loses in one step is the law's friction times the wall."
function friction()
    U = .08; nu = 2e-4; w = 0.; r = 0.; for cut in (0., .3, .8); a = 2 + cut; s = HBox.setup(; nx=8, ny=4, nz=24, level(8, a, 22)..., nu, u2=(x, z) -> (U, 0., 0., 0.), BARE..., friction=(true, false)); HBox.step!(s, 3)
        v = vel(s, 1)[4, 2, :]; y = a + Float64(s.sample) + .5; k = floor(Int, y); want = lawof(v[k]*(k + 1 - y) + v[k+1]*(y - k), Float64(s.sample), nu)^2; m0 = HBox.mass(s); p = HBox.momentum(s)[1]; HBox.step!(s, 1); w = max(w, abs((p - HBox.momentum(s)[1])/32/want - 1)); r = max(r, abs(Array(s.wm)[1, 4]/want - 1), abs(HBox.mass(s)/m0 - 1)); end
    say(w < 1e-3 && r < 1e-3, @sprintf("P11 friction on a level wall that cuts the cells at 0, 0.3 and 0.8: lost momentum off by %.1e, friction told by %.1e of the law's", w, r))
end
"The same in the wall of the channel program, tilted by 14, 27 and 45 degrees; and without friction a stream along such a wall loses nothing."
function tilted()
    U = .08; nu = 2e-4; e = 0.; o = 0.; for S in (.25, .5, 1.), friction in (true, false); c = 1/sqrt(1 + S^2); nx = 16; nz = 40; dir = (c, 0., c*S); s = VB.setup(((2., S, 1), (nz - 2., S, -1)); nx, ny=4, nz, sh=mod(round(Int, nx*S), nz), nu, friction, sgs=:none, csgs=0., mix=0., u0=(x, y, z) -> U .* dir, T=Float64); VB.step!(s, 3)
        m0 = VB.mass(s); p = VB.momentum(s); VB.step!(s, 1); d = p .- VB.momentum(s); want = 2*nx*4/c*lawof(U, 3.5, nu)^2; friction ? (e = max(e, abs(sum(d .* dir)/want - 1))) : (o = max(o, maximum(abs, d)/want)); o = max(o, abs(VB.mass(s)/m0 - 1)); end
    say(e < 1e-3 && o < 1e-9, @sprintf("P12 friction on walls tilted by 14, 27 and 45 degrees: lost momentum off by %.1e of the law's; without friction %.1e of it is lost", e, o))
end
"Layered flow between walls that cut the cells, with a given friction and the force that balances it: the parabola must stand."
function parabola()
    nu = .02; H = 16.; tau = 1e-5; a = 2.7; F = 2tau/H; ex(y) = .03 + tau/nu*y*(1 - y/H); s = HBox.setup(; nx=4, ny=4, nz=22, level(4, a, a + H)..., nu, F=(F, 0., 0.), stress=(tau, tau), slim=.02, u2=(x, z) -> (ex(z - a), 0., 0., 0.), BARE..., friction=(true, true))
    p = HBox.momentum(s)[1]; HBox.step!(s, 20000); v = vel(s, 1); e = maximum(abs(v[1, 1, k] - ex(k - 1 + s.loc[3, 1, k] - a)) for k in 1:22 if s.vol[1, k] > 0)/(tau/nu*H/4); d = HBox.momentum(s)[1]/p - 1; say(e < .02 && abs(d) < 1e-8, @sprintf("P13 parabola with given friction, 20000 steps: off by %.4f of its height, momentum changed by %.1e", e, d))
end
"The made-up eddies of the inflow: their stresses against those the text of inflow.jl promises."
function eddies()
    Random.seed!(1); del = 30.; U = .08; ut = .0028; ny = 60; n = 35; d = [k - .5 for k in 1:n]; E = Eddies(CPU(), Float64, ny, n, d, del, ut, U); up = zeros(ny, n, 3); S = zeros(4); W = zeros(4); N = 6000; K = (4, 7, 10, 13, 16, 20)
    for _ in 1:N; refresh!(E); put!(up, E); for k in K; for q in 1:3; S[q] += sum(abs2, @view up[:, k, q])/ny; end; S[4] += sum(up[j, k, 1]*up[j, k, 3] for j in 1:ny)/ny; end; end
    for k in K; e = d[k]/del; t = (1 - 3e^2 + 2e^3)*(1 - exp(-(d[k]/1.5)^2)); W .+= (3.33t, 2t, 1.33t, -t); end; r = S ./ (N*ut^2) ./ W
    say(all(.75 .< r .< 1.25), @sprintf("P14 made-up eddies, strength along, across and up and their shear over the promised: %.2f %.2f %.2f %.2f", r...))
end
"Largest pressure left of a wave that ran against the stream, after it has met the inflow, over its height."
function left(soft)
    U = .08; nx = 90; A = 1e-3; cs = 1/sqrt(3); s = HBox.setup(; nx, ny=4, nz=12, level(nx, 2, 10)..., nu=.01, u2=(x, z) -> (U, 0., 0., 0.), ends=true, um=fill(U, 12), nup=1, soft, rin=1e-4, BARE...); z6 = ntuple(_ -> 0., 6)
        for k in 3:10, j in 1:4, i in 1:nx; c = i + nx*(j - 1 + 4*(k - 1)); r = A*exp(-((i - 30.5)/5)^2); o = B.populations(r, 1 + r, U - cs*r, 0., 0., z6, 0.); for q in 1:19; s.fa[c+s.N*(q-1)] = o[q]; end; s.ua[c] = U - cs*r; s.ua[c+3s.N] = r; end
    HBox.step!(s, 110); maximum(abs, vel(s, 4)[:, :, 3:10])/A
end
"A pressure wave that runs against the stream must leave through the inflow."
function wave()
    a = left(1.); b = left(0.); say(a < .15 && b > .7, @sprintf("P15 pressure wave at the inflow: %.2f of it comes back with soft=1, %.2f with soft=0", a, b))
end
"The flux of momentum along x carried across y must not depend on how the stream lies on the grid: <cx^2 cy^2> = 1/9 + (ux^2 + uy^2)/3 and likewise the two others."
function streams()
    e = 0.; for u in ((.1, 0., 0.), (0., 0., .12), (.05, -.07, .09)); f = B.populations(0., 1., u..., ntuple(_ -> 0., 6), 0.); C = (B.CX, B.CY, B.CZ); for (a, b) in ((1, 2), (1, 3), (2, 3)); e = max(e, abs(sum((f[q] + B.WT[q])*C[a][q]^2*C[b][q]^2 for q in 1:19) - 1/9 - (u[a]^2 + u[b]^2)/3)); end; end
    say(e < 1e-12, @sprintf("P16 streams along and across the grid carry momentum alike: largest error %.1e", e))
end
"law.jl: without eddies the friction under a pressure slope P is nu u/h - P h/2; and the extra friction of a known slope has the size and sign of the same balance worked out here."
function law()
    NU = 1e-3; h = 1e-3; e = maximum(abs(thin(.01, h, P, 0., NU; KA=0.)/(NU*.01/h - P*h/2) - 1) for P in (0., 5., -5.))
    M = 300; U = .08; NU = 1/936000; nx = 90; s = HBox.setup(; nx, ny=4, nz=16, level(nx, 2, 14)..., nu=U*M*NU, u2=(x, z) -> (U, 0., 0., 0.), BARE..., friction=(true, false)); r = Float64[]
    for P in (.5, -.5); for i in 1:nx; s.st[i, :, 1] .= .5U; s.st[i, :, 4] .= 3U^2*P*(i - .5)/M; end; s.nst = 1; l = Law(s, M, U, NU); renew!(l, s, 1., true); y = 3.5/M; w = thin(.5, y, P, -P, NU) - thin(.5, y, 0., 0., NU); push!(r, s.ex[nx÷2]/U^2/w); push!(r, sign(s.ex[nx÷2]) == -sign(P)); end
    say(e < 1e-4 && abs(r[1] - 1) < .01 && abs(r[3] - 1) < .01 && r[2] == r[4] == 1, @sprintf("P17 friction out of balance: laminar answer off by %.1e; extra friction under a rising and a falling pressure %.3f and %.3f of the expected, %s", e, r[1], r[3], r[2] == r[4] == 1 ? "less where the pressure rises" : "WRONG SIGN"))
end
"The means over the span that a run stores (speeds, pressure, their squares and the shear u w; wall friction), against sums over the cells worked out here, two steps of a stream with noise in all three directions."
function means()
    Random.seed!(2); nx = 12; ny = 6; nz = 16; s = HBox.setup(; nx, ny, nz, level(nx, 2, 14)..., nu=1e-3, u2=(x, z) -> (.05 + .001z, .01, -.02, .02), BARE..., friction=(true, false)); w = zeros(nx, nz, 8); f = zeros(Int(s.p.ns)); HBox.clear!(s)
    for _ in 1:2; HBox.step!(s, 1); HBox.sample!(s); a = reshape(Array(s.ua), nx, ny, nz, 4); u, v, z, p = (a[:, :, :, d] for d in 1:4); for (m, q) in enumerate((u, v, z, p, u .^ 2, v .^ 2, z .^ 2, u .* z)); w[:, :, m] .+= dropdims(sum(q; dims=2); dims=2)/ny; end; f .+= vec(sum(reshape(Array(s.wm)[1, :], :, ny); dims=2))/ny; end
    in_air = Array(s.flag) .!= 0; off(m) = maximum(abs.(Array(s.st)[:, :, m] .- w[:, :, m])[in_air])/maximum(abs, w[:, :, m][in_air]); e = [off(m) for m in 1:8]; say(s.nst == 2 && maximum(e) < 1e-12 && maximum(abs, Array(s.sf) .- f) < 1e-12maximum(abs, f) && maximum(abs, f) > 0, @sprintf("P18 stored means of u v w p uu vv ww uw and of the friction: largest error %.1e", maximum(e)))
end
"The extra friction of law=1 (s.ex) acts on the stream with its own sign and size: in one step the stream loses the law's friction plus the extra, over the wall."
function extra()
    U = .08; nu = 2e-4; e = 0.; for share in (.5, -.5); s = HBox.setup(; nx=8, ny=4, nz=24, level(8, 2.3, 22)..., nu, u2=(x, z) -> (U, 0., 0., 0.), BARE..., friction=(true, false)); HBox.step!(s, 3)
        v = vel(s, 1)[4, 2, :]; y = 2.3 + Float64(s.sample) + .5; k = floor(Int, y); want = lawof(v[k]*(k + 1 - y) + v[k+1]*(y - k), Float64(s.sample), nu)^2; s.ex[1:8] .= share*want; p = HBox.momentum(s)[1]; HBox.step!(s, 1); e = max(e, abs((p - HBox.momentum(s)[1])/32/want - 1 - share)); end
    say(e < 1e-3, @sprintf("P19 extra friction of half the law's, along and against it: lost momentum off by %.1e of the law's", e))
end
"A stream that changes across the span only: the outer cells of a patch lie a quarter of a cell to either side of the cell around them and must hold the speed of their own place."
function across()
    ny = 16; A = .02; f(x, z) = (.05, 0., 0., 0.); L = PT.first_level(HBox.setup(; nx=40, ny, nz=24, level(40, 2, 22)..., nu=.01, u2=f, BARE...)); PT.add!(L, 12, 28, 12, x -> 2.; u2=f, friction=(false, false), sgs=:none, mix=0.); s = L[1].s; speed(y) = .05 + A*sin(2pi*y/ny)
    for c in 1:s.N; s.flag[(c - 1) % 40 + 1, (c - 1) ÷ (40ny) + 1] == 0 && continue; o = B.populations(0., 1., speed((c - 1) ÷ 40 % ny + .5), 0., 0., ntuple(_ -> 0., 6), 1.); for q in 1:19; s.fa[c+s.N*(q-1)] = o[q]; end; end
    PT.ring!(L, 2, 1); v = vel(L[2].s, 1); nx, _, nz = size(v); e = maximum(abs(v[i, j, k] - speed((j - .5)/2)) for i in (1, 2, nx - 1, nx), j in 1:2ny, k in 8:nz-2)/A
    say(e < .01, @sprintf("P20 stream that changes across the span, at the edge of a patch: speed off by %.4f of the change", e))
end
"The mixing length near the wall, above the cells that touch the wall: the first collision in an even shear G takes nu_t(d) G from the stream above a height d, nu_t = 0.4 d exp(-2 (d/h)^2) times the friction speed; it shows in the step after. Later the bend that the friction puts into the stream would hide it."
function mixing()
    G = .002; h = 2.; e = Float64[]; for (a, faces) in ((2., 5:7), (2.4, 6:7)); s = HBox.setup(; nx=8, ny=4, nz=40, level(8, a, 38)..., nu=1e-3, u2=(x, z) -> (.04 + G*(z - a), 0., 0., 0.), BARE..., friction=(true, false), mix=h, sigma=0.)
        above(k) = (f = Array(s.fa); sum(f[4+8*(1+4*(m-1))+s.N*(q-1)]*B.CX[q] for m in k:20, q in 1:19)); HBox.step!(s, 1); p = above.(faces); ut = Array(s.wut)[4]; HBox.step!(s, 1); nut(k) = (d = k - .5 - a; .4d*exp(-2(d/h)^2)*ut); append!(e, (p .- above.(faces)) ./ ((nut.(faces .- 1) .+ nut.(faces)) ./ 2 .* G) .- 1); end
    say(maximum(abs, e) < .03, "P21 mixing length above the cells at the wall, at five heights: lost momentum off by " * join((@sprintf("%.3f", x) for x in e), ", "))
end
const PARTS = ["mirror" => mirror, "tops" => tops, "force" => force, "friction" => friction, "tilted" => tilted, "parabola" => parabola, "eddies" => eddies, "wave" => wave, "streams" => streams, "law" => law, "means" => means, "extra" => extra, "across" => across, "mixing" => mixing]
for (n, f) in PARTS; (isempty(ARGS) || n in ARGS) && f(); end
