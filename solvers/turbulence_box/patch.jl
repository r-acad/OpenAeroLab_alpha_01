# patch.jl: patches of finer cells inside the box of hbox.jl, each half the cell size and half the time step of the one around it (README.md, 30 December). Each patch is a box of hbox.jl of its own, with its own walls and tables.
# What passes between the two cell sizes is what src/octree_q19/coupling.jl passes: density, speed and the stress out of balance, the stress rescaled by tau_f/(2 tau_c), and the populations rebuilt from them (of a collision that keeps nothing else, so nothing is lost).
#   in:  the two outermost columns at each end and the two top layers of the patch (one cell of the box around it), from the cell around them and a straight slope through its neighbours; old and new state blended for the half step
#   out: every cell of the box under the patch gets the mean of its eight children by their fluid volumes; so the box holds the whole flow
# Use sigma = 0.98 (or less) in every box of a run with patches: 2 % of the stress then comes from the speed's gradients. With sigma = 1 and almost no viscosity nothing damps the part of the stress that changes its sign from cell to cell,
# and at the change of cell size it carries a false pressure jump (0.13 to 0.24 in Cp behind a hump, larger with coarser cells) that acts as a resistance. src/octree_q19 has the same value (hrr_sigma). A patch takes the sigma of the box around it unless another is given.
# A force that drives the box acts on a patch too: half as large in its units, because its steps are half as long and its cells half as large.
# Lengths of a patch: i0, k0: the columns and layers of the box around it that lie before the patch's first; the patch's cell (i, j, k) lies in the box's cell (i0 + (i+1)/2, (j+1)/2, k0 + (k+1)/2).
module Patches
using KernelAbstractions, Printf, LinearAlgebra
using ..HBox; using ..HBox.VBox.LBMBox: populations, moments, pineq, at, Q
mutable struct Level{S}; s::S; parent::Int; i0::Int; k0::Int; ic::Int; kc::Int; tin; tout; edge; band::Matrix{Bool}; w; om::NTuple{2,Float64}; kernels; fl; end      # ic, kc: how many cells of the box around it lie under the patch, along and up (the ring not counted)
"The ten moments of a cell: density, speed, stress out of balance (after the collision)."
@inline function ten(f, c, N)
    dv, mx, my, mz, P = moments(ntuple(q -> (@inbounds f[c + N*(q - 1)]), Val(Q))); T = typeof(dv); r = one(T) + dv; a = one(T)/r; ux = mx*a; uy = my*a; uz = mz*a; (dv, ux, uy, uz, pineq(dv, r, ux, uy, uz, P)...); end
@inline blend(a, b, w::T) where T = ntuple(m -> (one(T) - w)*a[m] + w*b[m], Val(10))
@inline mix(a, b, c, w) = ntuple(m -> a[m] + w*(b[m] - c[m]), Val(10))
const BAND = 8      # cells of the box around a patch, inwards from its edge, that are renewed every step: further than one step carries anything (gradient, facet, its sampling point, cell)
# the ten moments of the cells the ring reads (list: their places in the first row)
@kernel function strip!(Z, @Const(f), @Const(list), nxc, Nc)
    u, j = @index(Global, NTuple)
    @inbounds begin; a = ten(f, Int(list[u]) + nxc*(j - 1), Nc); Base.Cartesian.@nexprs 10 m -> Z[u, j, m] = a[m]; end
end
@inline ten10(Z, u, j) = @inbounds Base.Cartesian.@ntuple 10 m -> Z[u, j, m]
@inline between(Zo, Zn, u, j, nyc, half) = (r = j < 1 ? j + nyc : j > nyc ? j - nyc : j; half ? (a = ten10(Zo, u, r); blend(a, ten10(Zn, u, r), eltype(a)(0.5))) : ten10(Zo, u, r))
# one cell of the ring: from the cell around it (gc: its place in the list) and four neighbours in the plane (gn, weights gw), two across the span. half: midway between the old moments Zo and the new Zn; else Zo, which then holds the new ones
# F2: half the force of one of the patch's steps. The particles hold the speed after the step, the table uf the speed in its middle (bulk!, wall!)
@kernel function ringfill!(ff, uf, @Const(Zo), @Const(Zn), @Const(gc), @Const(gi), @Const(gn), @Const(gw), nyc, nxf, Nf, half::Bool, scale::T, keep::T, F2::NTuple{3,T}) where T
    g, j = @index(Global, NTuple)
    @inbounds begin
        jc = (j + 1) ÷ 2; a0 = between(Zo, Zn, gc[g], jc, nyc, half); a = a0
        Base.Cartesian.@nexprs 4 m -> if gw[g, m] != zero(T); a = mix(a, between(Zo, Zn, gn[g, m], jc, nyc, half), a0, gw[g, m]); end
        w = isodd(j) ? -T(0.125) : T(0.125); a = mix(a, between(Zo, Zn, gc[g], jc + 1, nyc, half), between(Zo, Zn, gc[g], jc - 1, nyc, half), w)
        c = Int(gi[g]) + nxf*(j - 1); z = scale; o = populations(a[1], one(T) + a[1], a[2], a[3], a[4], (z*a[5], z*a[6], z*a[7], z*a[8], z*a[9], z*a[10]), keep)
        Base.Cartesian.@nexprs 19 q -> ff[c + Nf*(q - 1)] = o[q]
        uf[c] = a[2] - F2[1]; uf[c+Nf] = a[3] - F2[2]; uf[c+2Nf] = a[4] - F2[3]; uf[c+3Nf] = a[1]
    end
end
# one cell of the box under the patch: the mean of its children (rc: its place in the first row; ri: the place of the first of four in the patch's first row; rw: their weights). F2: half the force of one of the box's steps
@kernel function undermean!(fc, uc, @Const(ff), @Const(rc), @Const(ri), @Const(rw), nxc, Nc, nxf, nyf, Nf, scale::T, keep::T, F2::NTuple{3,T}) where T
    g, j = @index(Global, NTuple)
    @inbounds begin
        a = ntuple(_ -> zero(T), Val(10)); r = zero(T)
        for dk in 0:1, di in 0:1; w = T(0.5)*rw[g, 1 + di + 2dk]; w > zero(T) || continue
            for dj in 0:1; c = Int(ri[g]) + di + nxf*(2j - 2 + dj + nyf*dk); b = ten(ff, c, Nf); d = one(T) + b[1]; r += w*b[1]; a = (a[1], a[2] + w*d*b[2], a[3] + w*d*b[3], a[4] + w*d*b[4], a[5] + w*b[5], a[6] + w*b[6], a[7] + w*b[7], a[8] + w*b[8], a[9] + w*b[9], a[10] + w*b[10]); end; end
        i = one(T)/(one(T) + r); ux = a[2]*i; uy = a[3]*i; uz = a[4]*i; z = scale; o = populations(r, one(T) + r, ux, uy, uz, (z*a[5], z*a[6], z*a[7], z*a[8], z*a[9], z*a[10]), keep); c = Int(rc[g]) + nxc*(j - 1)
        Base.Cartesian.@nexprs 19 q -> fc[c + Nc*(q - 1)] = o[q]
        uc[c] = ux - F2[1]; uc[c+Nc] = uy - F2[2]; uc[c+2Nc] = uz - F2[3]; uc[c+3Nc] = r
    end
end
"""
    add!(levels, i1, i2, k2, wall; kw...) -> Level

A patch over the columns i1 to i2 and up to the layer k2 of the last box of `levels` (cells of that box, the ring not counted). wall(x): the lower wall's height at x, both in that box's cells. kw: what HBox.setup takes besides sizes, walls and viscosity.
The force that drives the flow is the first box's: the patch takes its share by itself; F may be repeated here, in the first box's units. sigma: the box's, unless given.
Inside another patch the top must stay two layers below that patch's top layer of fluid: its outermost layer and columns are filled only after the inner patch has read them.
"""
function add!(levels, i1, i2, k2, wall; u2, F=nothing, sigma=Float64(levels[end].s.p.sigma), kw...)
    G = (levels[1].s.p.Fx, levels[1].s.p.Fy, levels[1].s.p.Fz); F === nothing || all(oftype(b, a) == b for (a, b) in zip(F, G)) || error("the force $F given for the patch is not the first box's, $(Float64.(G))")
    P = levels[end].s; T = eltype(P.fa); i0 = i1 - 2; kt = levels[end].parent > 0 ? Int(P.p.nz) - 3 : Int(P.p.nz)      # kt: the highest layer that is up to date when the patch's ring reads it
    k2 + 1 <= kt || error("the patch reaches layer $k2 of the patch around it, whose own top is filled only afterwards: $(kt - 1) at most")
    X(i) = i0 + i/2; nx = 2*(i2 - i1 + 3); z = [wall(X(i)) for i in 0:nx]; k0 = floor(Int, minimum(z)) - 1; k0 >= 0 && 3 <= i1 <= i2 <= Int(P.p.nx) - 2 || error("the patch (columns $i1 to $i2, from layer $(k0 + 1)) leaves its box: columns 3 to $(Int(P.p.nx) - 2), from layer 1")
    lid = 2*(k2 + 1 - k0); nz = lid + 2; zl = [2*(a - k0) for a in z]; maximum(zl) < lid - 6 || error("the patch is lower than its wall"); nu = 2*Float64(P.p.nu); ny = 2*Int(P.p.ny); be = P.be
    s = HBox.setup(; nx, ny, nz, zl, zu=fill(float(lid), nx + 1), nu, open=true, ends=false, um=nothing, u2=(x, y) -> u2(i0 + x/2, k0 + y/2), backend=be, T, sigma, F=(Float64(P.p.Fx)/2, Float64(P.p.Fy)/2, Float64(P.p.Fz)/2), kw...)
    nxc = Int(P.p.nx); nyc = Int(P.p.ny); nzc = Int(P.p.nz); cc(i, k) = i + nxc*nyc*(k - 1); cf(i, k) = i + nx*ny*(k - 1); V(i, k) = 1 <= k <= nzc ? P.vol[clamp(i, 1, nxc), k] : 0.; ctr(i, k) = (i - 1 + P.loc[1, i, k], k - 1 + P.loc[3, i, k])
    # the ring: the straight slope through the neighbours that hold fluid, by least squares over their centroids; without walls +-1/8 of the difference across the cell
    gc = Int32[]; gi = Int32[]; gn = NTuple{4,Int32}[]; gw = NTuple{4,Float64}[]; nb = ((1, 0), (-1, 0), (0, 1), (0, -1)); here(i, k) = V(i, k) > 0 && k <= kt && !(levels[end].parent > 0 && (i < 2 || i > nxc - 1))      # the outermost columns and the top layer of a patch are not renewed yet when a patch inside reads it: no slope from there
    for k in 1:lid, i in 1:nx; (i <= 2 || i > nx - 2 || k > lid - 2) && s.vol[i, k] > 0 || continue; ip = i0 + (i + 1) ÷ 2; kp = k0 + (k + 1) ÷ 2
        V(ip, kp) > 0 || ((ip, kp) = (ip, kp + 1)); V(ip, kp) > 0 || error("a ring cell without a cell around it"); c = ctr(ip, kp); d = (X(0) + (i - 1 + s.loc[1, i, k])/2 - c[1], k0 + (k - 1 + s.loc[3, i, k])/2 - c[2]); A = zeros(2, 2); r = [(0., 0.) for _ in 1:4]
        for (m, (a, b)) in enumerate(nb); here(ip + a, kp + b) || continue; r[m] = ctr(ip + a, kp + b) .- c; A .+= [r[m][1]^2 r[m][1]*r[m][2]; r[m][1]*r[m][2] r[m][2]^2]; end
        g = pinv(A)*[d...]; push!(gc, cc(ip, kp)); push!(gi, cf(i, k)); push!(gn, ntuple(m -> here(ip + nb[m][1], kp + nb[m][2]) ? cc(ip + nb[m][1], kp + nb[m][2]) : cc(ip, kp), 4)); push!(gw, ntuple(m -> r[m][1]*g[1] + r[m][2]*g[2], 4)); end
    par = levels[end]; band = zeros(Bool, nxc, nzc); deep(i, k) = min(i - i1, i2 - i, k2 - k) >= BAND && !(par.parent > 0 && par.band[par.i0 + (i + 1) ÷ 2, par.k0 + (k + 1) ÷ 2]); for k in k0+1:k2, i in i1:i2; band[i, k] = !deep(i, k); end
    rc = Int32[]; ri = Int32[]; rw = NTuple{4,Float64}[]; el = Int[]; for k in k0+1:k2, i in i1:i2; V(i, k) > 0 || continue; a = 2*(i - i0) - 1; b = 2*(k - k0) - 1; v = (s.vol[a, b], s.vol[a+1, b], s.vol[a, b+1], s.vol[a+1, b+1]); sum(v) > 0 || continue; push!(rc, cc(i, k)); push!(ri, cf(a, b)); push!(rw, v ./ sum(v)); band[i, k] && push!(el, length(rc)); end
    li = sort(unique([gc; [n[m] for (n, w) in zip(gn, gw) for m in 1:4 if T(w[m]) != 0]])); pl = Dict(c => Int32(u) for (u, c) in enumerate(li)); gu = [pl[c] for c in gc]; nu4 = [ntuple(m -> T(w[m]) != 0 ? pl[n[m]] : Int32(1), 4) for (n, w) in zip(gn, gw)]; Z() = KernelAbstractions.zeros(be, T, length(li), nyc, 10)
    up(x) = (y = KernelAbstractions.allocate(be, eltype(x), size(x)); copyto!(y, x); y); mat(v) = T[r[m] for r in v, m in 1:4]; imat(v) = Int32[r[m] for r in v, m in 1:4]
    push!(levels, Level(s, length(levels), i0, k0, i2 - i1 + 1, k2 - k0, (up(gu), up(gi), up(imat(nu4)), up(mat(gw)), length(gc), up(li), length(li), Z(), Z()), (up(rc), up(ri), up(mat(rw)), length(rc)), (up(rc[el]), up(ri[el]), up(mat(rw[el])), length(el)), band, nothing, (1/(3*Float64(P.p.nu) + .5), 1/(3nu + .5)), (ringfill!(be), undermean!(be), strip!(be)), Array(s.flag))); ring!(levels, length(levels), 1); levels[end]
end
first_level(s) = Any[Level(s, 0, 0, 0, 0, 0, nothing, nothing, nothing, zeros(Bool, 0, 0), nothing, (0., 0.), nothing, Array(s.flag))]
"Fills the ring of patch l at the time t of the last step of the box around it: 1 (after it, and after the means under the patch) or 0.5, between the moments kept from the last call with 1 and the new ones."
function ring!(L, l, t)
    a = L[l]; f = a.s; c = L[a.parent].s; T = eltype(f.fa); (oc, of) = a.om; g = a.tin; z = 1/of/(2/oc)/(1 - oc)
    half = t == 0.5; half || t == 1 || error("the ring is filled at 0.5 or 1")
    a.kernels[3](half ? g[9] : g[8], c.fa, g[6], Int(c.p.nx), c.N; ndrange=(g[7], Int(c.p.ny))); a.kernels[1](f.fa, f.ua, g[8], g[9], g[1], g[2], g[3], g[4], Int(c.p.ny), Int(f.p.nx), f.N, half, T(z), T(1 - of), (f.p.Fx, f.p.Fy, f.p.Fz) ./ 2; ndrange=(g[5], Int(f.p.ny)))
end
"The means of the patch l into the cells under it; full = false: only into the band along its edge, all that the flow around it can feel within a step."
function under!(L, l; full=true)
    a = L[l]; f = a.s; c = L[a.parent].s; T = eltype(f.fa); (oc, of) = a.om; g = full ? a.tout : a.edge; g[4] == 0 && return; z = (2/oc)/(1/of)/(1 - of)
    a.kernels[2](c.fa, c.ua, f.fa, g[1], g[2], g[3], Int(c.p.nx), c.N, Int(f.p.nx), Int(f.p.ny), f.N, T(z), T(1 - oc), (c.p.Fx, c.p.Fy, c.p.Fz) ./ 2; ndrange=(g[4], Int(c.p.ny)))
end
"One step of box l and two of each patch inside."
function step!(L, l=1; before=nothing)
    HBox.step!(L[l].s, 1; before, wait=false); l == length(L) && return
    step!(L, l + 1); ring!(L, l + 1, 0.5); step!(L, l + 1); under!(L, l + 1; full=false); ring!(L, l + 1, 1)
end
"n steps; at the end every cell under a patch holds the patch's mean again (between, only the band along its edge does)."
steps!(L, n; before=nothing) = (for _ in 1:n; step!(L; before); end; for l in length(L):-1:2; under!(L, l); end; KernelAbstractions.synchronize(L[1].s.be); L)
"The state at the start: the patches' means into the boxes, then the rings."
start!(L) = (for l in length(L):-1:2; under!(L, l); end; for l in 2:length(L); ring!(L, l, 1); end; L)
end
