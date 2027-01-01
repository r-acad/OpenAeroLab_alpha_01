# inlet.jl: the surrounding RANS flow as the box needs it (field.jl), and made-up eddies with the RANS flow's own stresses that enter on the finest cells. Lengths in chords, speeds over the far stream unless a name says cells.
using KernelAbstractions, LinearAlgebra, Random
const LINES = [split(l, ',') for l in Iterators.drop(eachline(joinpath(@__DIR__, "../results/lines.csv")), 1)]; wallline(n) = [(parse(Float64, a[2]), parse(Float64, a[3])) for a in LINES if a[1] == n]
"Height of a line given by points, straight between them, level beyond both ends."
at1(P, x) = (x = clamp(x, P[1][1], P[end][1]); k = clamp(searchsortedlast(P, (x, Inf)), 1, length(P) - 1); a = P[k]; b = P[k+1]; a[2] + (b[2] - a[2])*(x - a[1])/(b[1] - a[1]))
const SURF = let S = [(F0.X[1, i], F0.Y[1, i]) for i in 1:577 if F0.X[1, i] <= 1.0005], i0 = argmin(first.(S)); A = sort(S[1:i0]); B = sort(S[i0:end]); at1(A, .5) > at1(B, .5) ? A : B; end
const LOW = [[p for p in SURF if p[1] < .9999]; wallline("tail")]; const TOP = wallline("top")
"Shear -u'w' of the RANS flow (over the far stream's square): eddy viscosity times the speed's slope, held to 0.31 k."
function shear(x, y; e=4e-4); k, om = at(x, y, :k, :om); s = (at(x, y + e, :u)[1] - at(x, y - e, :u)[1])/2e; clamp(k/om*s, -.31k, .31k); end
"Pull of the lower side's stream on the line behind the tail, along it: the shear of the RANS flow there (eddy viscosity times the slope of the speed across the line)."
function pull(x; e=1.5e-3); x < 1.004 && return pull(1.004; e); y = at1(LOW, x); S = (at1(LOW, x + .002) - at1(LOW, x - .002))/.004; c = 1/sqrt(1 + S^2); n = (-S*c, c); q(d) = (a = at(x + d*n[1], y + d*n[2], :u, :v); a[1]*c + a[2]*S*c); k, om = at(x, y, :k, :om); s = (q(e) - q(-e))/2e; clamp(k/om*s, -.31k, .31k); end      # as friction counts: what the fluid above the line loses; negative where the lower stream is faster and drags it along
mutable struct Gusts{T}; be; ny::Int; n::Int; R; A; B; fy; fz; t1; t2; w; S; am::NTuple{2,T}; um; vm; up; sh; dn; end
"Eddies for ny cells of span and the n lowest layers of a patch: d heights over the wall (cells), del the layer (cells), uw, k: shear and energy at these heights (box units), uc: the speed that carries them. Along, across the span and up 1.0, 0.6 and 0.4 of k. Sizes as in inflow.jl: 0.15 and 0.06 of the layer across and up, 0.7 and 0.4 along, the small ones near the wall."
function Gusts(be, T, ny, n, d, del, uw, k, uc, um, vm, dn; size1=1.)
    up(x) = (z = KernelAbstractions.allocate(be, eltype(x), size(x)); copyto!(z, x); z); L = size1 .* (.15del, .06del); X = size1 .* (.7del, .4del); ga(r, l) = exp(-r^2/2/(max(l, 1.5)/sqrt(pi))^2); nrm(M) = M ./ sqrt.(sum(abs2, M; dims=2)); ex = 12
    fy = [up(T.(nrm([ga(min(abs(i - j), ny - abs(i - j)), l) for i in 1:ny, j in 1:ny]))) for l in L]; fz = [up(T.(permutedims(nrm([ga(i + ex - j, l) for i in 1:n, j in 1:n+2ex])))) for l in L]; am = Tuple(T(exp(-1/(x/uc/2))) for x in X)
    S = zeros(n, 4); for m in 1:n; d[m] > 0 && k[m] > 0 || continue; f = (1 - exp(-(d[m]/1.5)^2))*clamp((1.3 - d[m]/del)/.2, 0, 1); a = sqrt(k[m]); c = -uw[m]/a; S[m, :] .= sqrt(f) .* (a, c, sqrt(max(.4k[m] - c^2, 0.)), sqrt(.6k[m])); end
    w = sqrt.(clamp.(d ./ del ./ .15, 0, 1)); z3() = KernelAbstractions.zeros(be, T, ny, n, 3); E = Gusts{T}(be, ny, n, KernelAbstractions.zeros(be, T, ny, n + 2ex), (z3(), z3()), (z3(), z3()), fy, fz, KernelAbstractions.zeros(be, T, ny, n + 2ex), KernelAbstractions.zeros(be, T, ny, n), up(T.(w')), up(T.(S)), am, up(T.(um)), up(T.(vm)), z3(), up(T[d[m] <= 0 ? 0 : d[max(m-1, 1)] <= 0 ? um[min(m+1, n)] - um[m] : (um[min(m+1, n)] - um[m-1])/2 for m in 1:n]), up(T.(dn)))
    for _ in 1:round(Int, 6X[1]/uc); renew_gusts!(E); end; E; end
function renew_gusts!(E::Gusts{T}) where T
    for m in 1:2; a = E.am[m]; for q in 1:3; randn!(E.R); mul!(E.t1, E.fy[m], E.R); mul!(E.t2, E.t1, E.fz[m]); v = view(E.A[m], :, :, q); v .= a .* v .+ sqrt(1 - a^2) .* E.t2; x = view(E.B[m], :, :, q); x .= a .* x .+ (1 - a) .* v; end; end
    c = map(a -> (1 + a)/sqrt(1 + a^2), E.am); g(q) = (E.w .* c[1] .* view(E.B[1], :, :, q) .+ sqrt.(1 .- E.w .^ 2) .* c[2] .* view(E.B[2], :, :, q)); r1 = g(1); r2 = g(2); r3 = g(3); S(i) = view(E.S, :, i:i)'; up = E.up
    view(up, :, :, 1) .= S(1) .* r1; view(up, :, :, 3) .= S(2) .* r1 .+ S(3) .* r2; view(up, :, :, 2) .= S(4) .* r3; for q in (1, 3); v = view(up, :, :, q); v .-= sum(v)/length(v); end; E; end
# the two first columns of a patch: density dn (the RANS flow's profile at the level of the box), speeds of the RANS flow with the eddies on top, and the stress that belongs to the slope sh of the mean speed
@kernel function enter!(ff, uf, @Const(um), @Const(vm), @Const(up), @Const(sh), @Const(dn), @Const(flag), nx, ny, N, tau::T) where T
    i, j, k = @index(Global, NTuple)
    @inbounds if flag[i, k] != 0x00; c = i + nx*(j - 1 + ny*(k - 1)); dv = dn[k]; z = zero(T); u = um[k] + up[j, k, 1]; v = up[j, k, 2]; w = vm[k] + up[j, k, 3]
        o = HBox.populations(dv, one(T) + dv, u, v, w, (z, z, z, z, -tau/T(3)*(one(T) + dv)*sh[k], z), one(T) - one(T)/tau); Base.Cartesian.@nexprs 19 q -> ff[c + N*(q - 1)] = o[q]; uf[c] = u; uf[c+N] = v; uf[c+2N] = w; uf[c+3N] = dv; end
end
enter(E::Gusts{T}) where T = (k = enter!(E.be); s -> (renew_gusts!(E); k(s.fa, s.ua, E.um, E.vm, E.up, E.sh, E.dn, s.flag, Int(s.p.nx), Int(s.p.ny), s.N, T(3s.p.nu + .5); ndrange=(2, E.ny, E.n)); nothing))
