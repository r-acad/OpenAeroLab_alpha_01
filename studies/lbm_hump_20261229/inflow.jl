# inflow.jl: turbulent boundary layer for the first column of the box: mean speed (law of the wall with a wake) and made-up eddies with given stresses and sizes, smooth in time and space (random numbers filtered along span and height, and twice in time; after Klein et al. 2003 and Xie and Castro 2008), refreshed at every step on the card or the processor
using KernelAbstractions, LinearAlgebra, Random
"Mean layer of thickness `del` (cells) below the speed U: friction speed and u(d); the wake's strength follows from u(del) = U, for a given friction speed from Nagib's law at the layer's own momentum thickness."
function layer(U, nu, del)
    ut = .036U; prof(ut) = (w = (U/ut - Float64(HBox.uplus(del*ut/nu)))/2; d -> d >= del ? U : ut*(Float64(HBox.uplus(d*ut/nu)) + 2w*sin(pi*d/2del)^2))
    th(f) = (n = 2000; sum((v = f((i - .5)*del/n)/U; v*(1 - v)) for i in 1:n)*del/n); for _ in 1:60; ut = .5ut + .5U/(log(U*th(prof(ut))/nu)/.384 + 4.127); end; f = prof(ut); ut, f, th(f); end
mutable struct Eddies{T}; be; ny::Int; n::Int; R; F1; F2; a1; a2; b1; b2; fy; fz; t1; t2; w; S; am::NTuple{2,T}; step::Int; end
"Eddies for ny cells of span and n cells of height, layer del, friction speed ut, stream U. Stresses in ut^2: shear t = 1 - 3 e^2 + 2 e^3 (e = d/del), and 3.33 t, 2 t, 1.33 t along, across and up. Sizes: 0.15 and 0.06 of the layer across and up, 0.7 and 0.4 along, the small ones near the wall."
function Eddies(be, T, ny, n, d, del, ut, U)
    up(x) = (z = KernelAbstractions.allocate(be, eltype(x), size(x)); copyto!(z, x); z); L = (.15del, .06del); X = (.7del, .4del); ga(r, l) = exp(-r^2/2/(max(l, 1.5)/sqrt(pi))^2); nrm(M) = M ./ sqrt.(sum(abs2, M; dims=2))
    fy = [up(T.(nrm([ga(min(abs(i - j), ny - abs(i - j)), l) for i in 1:ny, j in 1:ny]))) for l in L]; ex = 12; fz = [up(T.(permutedims(nrm([ga(i + ex - j, l) for i in 1:n, j in 1:n+2ex])))) for l in L]; am = Tuple(T(exp(-1/(x/(.8U)/2))) for x in X)
    e = clamp.(d ./ del, 0, 1); t = [d[k] <= 0 || d[k] >= del ? 0. : (1 - 3e[k]^2 + 2e[k]^3)*(1 - exp(-(d[k]/1.5)^2)) for k in 1:n]; w = sqrt.(clamp.(e ./ .15, 0, 1)); S = zeros(n, 4); for k in 1:n; t[k] > 0 || continue; a = sqrt(3.33t[k]); c = -t[k]/a; S[k, :] .= ut .* (a, c, sqrt(1.33t[k] - c^2), sqrt(2t[k])); end
    z3() = (z = KernelAbstractions.allocate(be, T, ny, n, 3); fill!(z, zero(T)); z); E = Eddies{T}(be, ny, n, up(zeros(T, ny, n + 2ex)), nothing, nothing, z3(), z3(), z3(), z3(), fy, fz, up(zeros(T, ny, n + 2ex)), up(zeros(T, ny, n)), up(T.(w')), up(T.(S)), am, 0); for _ in 1:round(Int, 6X[1]/(.8U)); refresh!(E); end; E; end
function refresh!(E::Eddies{T}) where T
    for m in 1:2; a = E.am[m]; A = m == 1 ? E.a1 : E.a2; B = m == 1 ? E.b1 : E.b2; for q in 1:3; randn!(E.R); mul!(E.t1, E.fy[m], E.R); mul!(E.t2, E.t1, E.fz[m]); v = view(A, :, :, q); v .= a .* v .+ sqrt(1 - a^2) .* E.t2; x = view(B, :, :, q); x .= a .* x .+ (1 - a) .* v; end; end; E.step += 1; E; end
function put!(up, E::Eddies{T}) where T
    c = map(a -> (1 + a)/sqrt(1 + a^2), E.am); g(q) = (E.w .* c[1] .* view(E.b1, :, :, q) .+ sqrt.(1 .- E.w .^ 2) .* c[2] .* view(E.b2, :, :, q)); r1 = g(1); r2 = g(2); r3 = g(3); S(i) = view(E.S, :, i:i)'
    view(up, :, :, 1) .= S(1) .* r1; view(up, :, :, 3) .= S(2) .* r1 .+ S(3) .* r2; view(up, :, :, 2) .= S(4) .* r3; for q in (1, 3); v = view(up, :, :, q); v .-= sum(v)/length(v); end; up; end
