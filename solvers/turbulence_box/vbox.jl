# vbox.jl: the box solver of box.jl with a conservative wall for cells cut by the wall at any angle (after Chen, Teixeira and Molvig, Int. J. Mod. Phys. C 9, 1281, 1998). See README.md.
# Each cell holds its fluid volume P (0 to 1); its populations are densities per fluid volume. The wall is made of flat facets. In one step the particles of direction c that lie within c of a facet of area A and normal n (volume A |c.n|, cut exactly out of the cells)
# reach it; the facet sends the same mass back along -c, shifted by a sliding speed along the wall which is solved for, so that the fluid loses exactly the law's friction along the wall and nothing else. Mass and momentum are kept to rounding, a uniform stream along the wall is kept exactly at any angle, and nothing is extrapolated.
# Second order (sw = 1, 28 December): a part of a cut cell carries the populations at its own centroid, f + df with df = 3 w ((c.du)(1 + 3 c.u) - u.du), du = gradient of the velocity times the distance from the cell's centroid; the parts of a cell add up to the cell, so mass and momentum stay exact.
module VBox
using KernelAbstractions, Printf
include("box.jl"); using .LBMBox: ISO, moments, pineq, populations, collide, subgrid, pfd_of, near_wall, uplus, utau_of, at, Q, CX, CY, CZ, WT, OPP, Par
const P3 = NTuple{3,Float64}
dot3(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]; cross3(a, b) = (a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])

"Volume, and centroid, of the unit cell with corner `lo` cut by the half-spaces n.x >= d."
function cut(lo, planes)
    v(a, b, c) = (lo[1] + a, lo[2] + b, lo[3] + c)::P3
    faces = [[v(0, 0, 0), v(0, 1, 0), v(0, 1, 1), v(0, 0, 1)], [v(1, 0, 0), v(1, 1, 0), v(1, 1, 1), v(1, 0, 1)], [v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(0, 0, 1)], [v(0, 1, 0), v(1, 1, 0), v(1, 1, 1), v(0, 1, 1)], [v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 1, 0)], [v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)]]
    for (n, d) in planes
        z(p) = (q = dot3(n, p) - d; abs(q) < 1e-11 ? 0. : q); any(p -> z(p) < 0, Iterators.flatten(faces)) || continue
        any(p -> z(p) > 0, Iterators.flatten(faces)) || return 0., (0., 0., 0.)
        new = Vector{P3}[]; cap = P3[]
        for f in faces; g = P3[]; for m in eachindex(f); a = f[m]; b = f[mod1(m + 1, length(f))]; za = z(a); zb = z(b); za >= 0 && push!(g, a); za == 0 && push!(cap, a); if za*zb < 0; t = za/(za - zb); p = a .+ t .* (b .- a); push!(g, p); push!(cap, p); end; end; length(g) >= 3 && push!(new, g); end
        pts = P3[]; for p in cap; any(q -> sum(abs, p .- q) < 1e-10, pts) || push!(pts, p); end
        if length(pts) >= 3; m = reduce((a, b) -> a .+ b, pts) ./ length(pts); a = pts[1] .- m; a = a ./ sqrt(dot3(a, a)); nn = n ./ sqrt(dot3(n, n)); b = cross3(nn, a); sort!(pts; by=p -> atan(dot3(p .- m, b), dot3(p .- m, a))); push!(new, pts); end
        faces = new; end
    r = faces[1][1]; V = 0.; C = (0., 0., 0.)
    for f in faces, m in 2:length(f)-1; w = abs(dot3(f[1] .- r, cross3(f[m] .- r, f[m+1] .- r)))/6; V += w; C = C .+ w .* (r .+ f[1] .+ f[m] .+ f[m+1]) ./ 4; end
    V, V > 0 ? C ./ V : C
end
"Half-spaces of the region swept by the parallelogram p0 + a e1 + b e2 (0 <= a, b <= 1) moving by `c`."
function sweep(p0, e1, e2, c); D = dot3(e1, cross3(e2, c)); r = (cross3(e2, c) ./ D, cross3(c, e1) ./ D, cross3(e1, e2) ./ D); P = Tuple{P3,Float64}[]; for v in r; z = dot3(v, p0); push!(P, (v, z)); push!(P, ((-1.) .* v, -z - 1)); end; P; end

@kernel function bulk!(fb, ub, @Const(fa), @Const(ua), @Const(flag), @Const(near), @Const(wut), @Const(nt), p::Par{T}, N) where T
    c = @index(Global, Linear)
    @inbounds if flag[c] == 0x01 || flag[c] > 0x02
        nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1
        f = ntuple(q -> fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)], Val(Q))
        xp = at(i+1, j, k, nx, ny, nz, sh); xm = at(i-1, j, k, nx, ny, nz, sh); yp = at(i, j+1, k, nx, ny, nz, sh); ym = at(i, j-1, k, nx, ny, nz, sh); zp = at(i, j, k+1, nx, ny, nz, sh); zm = at(i, j, k-1, nx, ny, nz, sh); h = T(0.5)
        g = (h*(ua[xp] - ua[xm]), h*(ua[xp+N] - ua[xm+N]), h*(ua[xp+2N] - ua[xm+2N]), h*(ua[yp] - ua[ym]), h*(ua[yp+N] - ua[ym+N]), h*(ua[yp+2N] - ua[ym+2N]), h*(ua[zp] - ua[zm]), h*(ua[zp+N] - ua[zm+N]), h*(ua[zp+2N] - ua[zm+2N]))
        tau = T(3)*(p.nu + (p.sgs == Int32(3) ? nt[c] : subgrid(p.sgs, g, p.csgs) + near_wall(flag[c], g, p.hm, near[c] > 0 ? wut[near[c]] : zero(T)))) + h      # 3: a given mixing (tests)
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, p.sigma, pfd_of(g, one(T), tau), (p.Fx, p.Fy, p.Fz))
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz; ub[c+3N] = dv
    end
end
"What the populations of direction q change by when the velocity changes by d from u."
@inline dfq(q, u, d, ::Type{T}) where T = (cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); T(3)*T(WT[q])*((cx*d[1] + cy*d[2] + cz*d[3])*(one(T) + T(3)*(cx*u[1] + cy*u[2] + cz*u[3])) - (u[1]*d[1] + u[2]*d[2] + u[3]*d[3])) + (ISO ? (CX[q]^2 + CY[q]^2 + CZ[q]^2 == 2 ? T(1/12) : T(-1/6))*((one(T) - cx*cx)*u[1]*d[1] + (one(T) - cy*cy)*u[2]*d[2] + (one(T) - cz*cz)*u[3]*d[3]) : zero(T)))
"Gradient array (9 rows: du/dx, du/dy, du/dz of the three speeds) times the distance r."
@inline gdr(gw, w, x, y, z) = @inbounds (gw[1, w]*x + gw[4, w]*y + gw[7, w]*z, gw[2, w]*x + gw[5, w]*y + gw[8, w]*z, gw[3, w]*x + gw[6, w]*y + gw[9, w]*z)
# velocity gradient of the wall cells by least squares over the neighbours' centroids (weights lw)
@kernel function grad!(gw, @Const(ua), @Const(wc), @Const(lw), p::Par{T}, N) where T
    w = @index(Global, Linear)
    @inbounds begin
        c = Int(wc[w]); nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1; a1 = ua[c]; a2 = ua[c+N]; a3 = ua[c+2N]
        Base.Cartesian.@nexprs 9 m -> g_m = zero(T)
        for q in 2:Q; x = lw[1, q, w]; y = lw[2, q, w]; z = lw[3, q, w]; (x == zero(T) && y == zero(T) && z == zero(T)) && continue; o = at(i + CX[q], j + CY[q], k + CZ[q], nx, ny, nz, sh); d1 = ua[o] - a1; d2 = ua[o+N] - a2; d3 = ua[o+2N] - a3
            g_1 += x*d1; g_2 += x*d2; g_3 += x*d3; g_4 += y*d1; g_5 += y*d2; g_6 += y*d3; g_7 += z*d1; g_8 += z*d2; g_9 += z*d3; end
        Base.Cartesian.@nexprs 9 m -> gw[m, w] = p.sw*g_m
    end
end
# one facet: what reaches it (fp, fi, fw: the cells' populations and their share), the law's friction at the sampled speed, and what leaves (gs, by direction). sn: normal, two directions along the wall, inverse of the sliding speed's matrix (3), area
@kernel function facet!(gs, wut, wm, us, sg, @Const(gw), @Const(fr), @Const(fv), @Const(fa), @Const(ua), @Const(fp), @Const(fi), @Const(fw), @Const(fq), @Const(sn), @Const(ws), @Const(wsw), @Const(wys), p::Par{T}, N) where T
    s = @index(Global, Linear)
    @inbounds begin
        n = (sn[1, s], sn[2, s], sn[3, s]); b1 = (sn[4, s], sn[5, s], sn[6, s]); b2 = (sn[7, s], sn[8, s], sn[9, s])
        v1 = zero(T); v2 = zero(T); v3 = zero(T); Base.Cartesian.@nexprs 8 m -> (o = Int(ws[m, s]); z = wsw[m, s]; v1 += z*ua[o]; v2 += z*ua[o+N]; v3 += z*ua[o+2N])
        v1 = us[1, s] + p.tf*(v1 - us[1, s]); v2 = us[2, s] + p.tf*(v2 - us[2, s]); v3 = us[3, s] + p.tf*(v3 - us[3, s]); us[1, s] = v1; us[2, s] = v2; us[3, s] = v3
        w1 = v1*b1[1] + v2*b1[2] + v3*b1[3]; w2 = v1*b2[1] + v2*b2[2] + v3*b2[3]; U = sqrt(w1*w1 + w2*w2) + T(1e-12); ut = utau_of(U, wys[s], p.nu, wut[s]); wut[s] = ut; tw = p.wall == Int32(5) ? zero(T) : ut*ut; r1 = -tw*w1/U; r2 = -tw*w2/U; if p.wall == Int32(6); r1 = -sn[14, s]; r2 = zero(T); end      # 6: a given stress along the first direction (tests)
        if p.sw > zero(T); for d in 1:9; a = zero(T); for e in fp[1, s]:fp[11, s]-1; a += fv[e]*gw[d, Int(fr[4, e])]; end; sg[d, s] = a; end; for d in 0:2; a = zero(T); for e in fp[1, s]:fp[11, s]-1; a += fv[e]*ua[(fi[e] - 1) % N + 1 + d*N]; end; sg[10+d, s] = a; end; end
        wm[1, s] = -sn[13, s]*(r1*b1[1] + r2*b2[1]); wm[2, s] = -sn[13, s]*(r1*b1[2] + r2*b2[2]); wm[3, s] = -sn[13, s]*(r1*b1[3] + r2*b2[3])
        for m in 1:10; g = zero(T); for e in fp[m, s]:fp[m+1, s]-1; g += fw[e]*fa[fi[e]]; end; q = Int(fq[m, s]); if q > 0 && p.sw > zero(T); for e in fp[m, s]:fp[m+1, s]-1; o = (fi[e] - 1) % N + 1; g += fw[e]*dfq(OPP[q], (ua[o], ua[o+N], ua[o+2N]), gdr(gw, Int(fr[4, e]), fr[1, e], fr[2, e], fr[3, e]), T); end; end; gs[m, s] = g; q > 0 || continue; cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); cn = cx*n[1] + cy*n[2] + cz*n[3]; r1 -= T(2)*cn*g*(cx*b1[1] + cy*b1[2] + cz*b1[3]); r2 -= T(2)*cn*g*(cx*b2[1] + cy*b2[2] + cz*b2[3]); end
        x1 = sn[10, s]*r1 + sn[11, s]*r2; x2 = sn[11, s]*r1 + sn[12, s]*r2; x = x1*b1[1] + x2*b2[1]; y = x1*b1[2] + x2*b2[2]; z = x1*b1[3] + x2*b2[3]
        for m in 1:10; q = Int(fq[m, s]); q > 0 || continue; gs[m, s] += T(6)*T(WT[q])*(T(CX[q])*x + T(CY[q])*y + T(CZ[q])*z); end
    end
end
# one cell cut by the wall or next to it: pulled populations by their share (wth), and the facets' (cp, cs: index into gs, cw: share, cq: direction)
@kernel function wall!(fb, ub, @Const(fa), @Const(ua), @Const(gs), @Const(wut), @Const(wc), @Const(wth), @Const(cp), @Const(cs), @Const(cw), @Const(wd), @Const(near), @Const(gw), @Const(sg), @Const(cr), @Const(iw), @Const(wr), @Const(nt), p::Par{T}, N) where T
    w = @index(Global, Linear)
    @inbounds begin
        c = Int(wc[w]); nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1
        f = ntuple(Val(Q)) do q; t = wth[q, w]; a = t == zero(T) ? zero(T) : t*fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)]; for e in cp[q, w]:cp[q+1, w]-1; a += cw[e]*gs[cs[e]]; end
            if p.sw > zero(T)
                for e in cp[q, w]:cp[q+1, w]-1; o = (Int(cs[e]) - 1) ÷ 10 + 1; a += cw[e]*dfq(q, (sg[10, o], sg[11, o], sg[12, o]), gdr(sg, o, cr[1, e], cr[2, e], cr[3, e]), T); end
                r1 = wr[1, q, w]; r2 = wr[2, q, w]; r3 = wr[3, q, w]; if r1 != zero(T) || r2 != zero(T) || r3 != zero(T); o = at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh); a += t*dfq(q, (ua[o], ua[o+N], ua[o+2N]), gdr(gw, Int(iw[o]), r1, r2, r3), T); end
            end; a; end
        d = wd[w]; ut = wut[near[c]]; l = p.hm > zero(T) ? T(0.4)*d*exp(-T(2)*(d/p.hm)^2)*ut : zero(T); p.sgs == Int32(3) && (l = nt[c]); tau = T(3)*(p.nu + l) + T(0.5); a0 = ntuple(_ -> zero(T), Val(6))
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, one(T), a0, (p.Fx, p.Fy, p.Fz))
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz; ub[c+3N] = dv
    end
end

mutable struct State{T,A,B,I,M}; p::Par{T}; N::Int; nw::Int; ns::Int; fa::A; fb::A; ua::A; ub::A; flag::B; near::I; wut::A; wm::M; us::M; gs::M; fp::Any; fi::I; fw::A; fq::Any; sn::M; ws::Any; wsw::M; wys::A; wc::I; wth::M; cp::Any; cs::I; cw::A; wd::A; vol::Vector{Float64}; dist::Vector{Float64}; be; step::Int; kb; kf; kw; kg; gw::M; sg::M; lw::Any; fr::M; fv::A; cr::M; iw::I; wr::Any; nt::A; end

"""
    setup(walls; nx, ny, nz, sh, nu, F, friction, sample, tf, sgs, csgs, sigma, mix, u0, backend, T)

`walls`: planes z = a + S x as tuples (a, S, side), side +1 with the fluid above, -1 below, periodic with the box (z by nz); slopes up to 1. One facet for each column (i, j) of cells. `u0(x, y, z)`: starting velocity.
"""
function setup(walls; nx, ny, nz, sh=0, nu, F=(0., 0., 0.), friction=true, sample=3.5, tf=1., sgs=:wale, csgs=0.5, sigma=1., mix=2., sw=0., stress=(0., 0.), given=nothing, u0=(x, y, z) -> (0., 0., 0.), backend=CPU(), T=Float32)
    N = nx*ny*nz; L(i, j, k) = at(i, j, mod1(k, nz), nx, ny, nz, sh); P = ones(N); ctr = zeros(3, N); dist = fill(1e9, N); cl = zeros(Int, N)
    for k in 1:nz, j in 1:ny, i in 1:nx; ctr[:, L(i, j, k)] .= (i - .5, j - .5, k - .5); end
    inside(x, z) = (d = 1e9; for (a, S, side) in walls; e = side*(mod(side*(z - a - S*x) + nz/2, nz) - nz/2)*side; d = min(d, e/sqrt(1 + S^2)); end; d)      # for whole cells away from the wall: replaced below by the channel's own distance
    # channel: exactly one lower and one upper wall of the same slope
    length(walls) == 2 && walls[1][3] == 1 && walls[2][3] == -1 && walls[1][2] == walls[2][2] || error("one lower and one upper wall of the same slope"); (a, S, _), (b, _, _) = walls; co = 1/sqrt(1 + S^2); W = (b - a)*co
    dd(x, z) = (e = mod(z - S*x - a, nz)*co; e <= (W + nz*co)/2 ? min(e, W - e) : e - nz*co)      # negative in the wall
    for k in 1:nz, i in 1:nx; x = i - .5; z = k - .5; e = dd(x, z); V = 1.; C = (x, .5, z)
        if e < 1; m = round((z - S*x - (abs(mod(z - S*x - a + nz/2, nz) - nz/2) < abs(mod(z - S*x - b + nz/2, nz) - nz/2) ? a : b))/nz); lower = abs(mod(z - S*x - a + nz/2, nz) - nz/2) < abs(mod(z - S*x - b + nz/2, nz) - nz/2)      # the nearer wall, its copy m
            n = lower ? (-S*co, 0., co) : (S*co, 0., -co); d0 = lower ? (a + m*nz)*co : -(b + m*nz)*co; V, C = cut((i - 1., 0., k - 1.), [(n, d0)]); V < 1e-9 && (V = 0.); V > 1 - 1e-12 && (V = 1.); V > 0 && (e = n[1]*C[1] + n[3]*C[3] - d0); end
        for j in 1:ny; c = L(i, j, k); P[c] = V; dist[c] = V > 0 ? e : -1.; ctr[1, c] = C[1]; ctr[3, c] = C[3]; end; end
    # facets
    ns = 2nx*ny; sn = zeros(14, ns); fq = zeros(Int32, 10, ns); ws = zeros(Int32, 8, ns); wsw = zeros(8, ns); wys = fill(float(sample), ns); fp = zeros(Int32, 11, ns); fi = Int32[]; fw = Float64[]; fr = NTuple{4,Float64}[]; fv = Float64[]; got = Dict{Int,Vector{Tuple{Int,Int,Float64,P3}}}(); loc(c) = (ctr[1, c] - (c - 1) % nx, .5, ctr[3, c] - (c - 1) ÷ (nx*ny)); pos = zeros(3, ns)      # got: cell => (direction, index into gs, volume)
    s = 0; for (lw, z0) in ((1, a), (2, b)), i in 1:nx
        n = lw == 1 ? (-S*co, 0., co) : (S*co, 0., -co); p0 = (i - 1., 0., z0 + S*(i - 1)); e1 = (1., 0., S); e2 = (0., 1., 0.); A = 1/co; b1 = (co, 0., S*co); b2 = (0., 1., 0.); K = zeros(2, 2); D = Int[]; E = Vector{Tuple{NTuple{3,Int},Float64,P3}}[]
        for q in 2:Q; c = (Float64(CX[q]), Float64(CY[q]), Float64(CZ[q])); cn = dot3(c, n); cn > 1e-9 || continue; push!(D, q); V = Tuple{NTuple{3,Int},Float64,P3}[]; pl = sweep(p0, e1, e2, c); t = (dot3(c, b1), dot3(c, b2)); for u in 1:2, v in 1:2; K[u, v] += 6*WT[q]*cn*t[u]*t[v]; end
            cor = [p0 .+ x .* e1 .+ y .* e2 .+ w .* c for x in 0:1, y in 0:1, w in 0:1][:]; r(d) = floor(Int, minimum(p[d] for p in cor) + 1e-9):ceil(Int, maximum(p[d] for p in cor) - 1e-9) - 1
            for z in r(3), y in r(2), x in r(1); vol, cv = cut((float(x), float(y), float(z)), pl); vol > 1e-9 && push!(V, ((x + 1, y + 1, z + 1), vol, cv)); end; tot = sum(v[2] for v in V); abs(tot/(A*cn) - 1) < 1e-7 || error("a facet's volume is $tot, not $(A*cn)"); push!(E, V); end
        iK = inv(K); m0 = p0 .+ .5 .* e1 .+ .5 .* e2
        for j in 1:ny; s += 1; sn[:, s] .= (n..., b1..., b2..., iK[1, 1], iK[1, 2], iK[2, 2], A, stress[lw]); pos[:, s] .= (m0[1], j - .5, m0[3]); fp[1, s] = length(fi) + 1
            for m in 1:10; if m <= length(D); q = D[m]; fq[m, s] = q; cn = CX[q]*n[1] + CZ[q]*n[3]; tot = sum(v[2] for v in E[m]); mid = reduce((a, b) -> a .+ b, v[2] .* v[3] for v in E[m]) ./ tot; for (o, v, cv) in E[m]; c = L(o[1], mod1(o[2] + j - 1, ny), o[3]); lo = cv .- (o .- 1); P[c] > 0 || error("a facet reaches a solid cell, volume $v"); push!(fi, c + N*(OPP[q] - 1)); push!(fw, v/(A*cn)); push!(fr, ((lo .- loc(c))..., c)); push!(fv, v); push!(get!(got, c, Tuple{Int,Int,Float64,P3}[]), (q, m + 10*(s - 1), v, cv .- mid)); end; end; fp[m+1, s] = length(fi) + 1; end; e = fp[1, s]:length(fi); fv[e] ./= sum(fv[e])
            y = pos[:, s] .+ sample .* n; o = floor.(Int, y .+ .5); r = y .+ .5 .- o; tot = 0.; for m in 0:7; t = (m & 1, (m >> 1) & 1, (m >> 2) & 1); q = o .+ t; c = L(q[1], mod1(q[2], ny), q[3]); z = prod(t[d] == 1 ? r[d] : 1 - r[d] for d in 1:3); P[c] < 1 && (z = 0.); ws[m+1, s] = z > 0 ? c : 1; wsw[m+1, s] = z; tot += z; end; tot > .3 || error("sampling point in the wall"); wsw[:, s] ./= tot; end; end
    # cells: those that receive from a facet, or have a solid neighbour
    flag = zeros(UInt8, N); near = zeros(Int32, N); fc(i, j, lw) = (lw - 1)*nx*ny + (mod1(i, nx) - 1)*ny + j
    for k in 1:nz, j in 1:ny, i in 1:nx; c = L(i, j, k); P[c] > 0 || continue; solid = any(q -> P[L(i + CX[q], mod1(j + CY[q], ny), k + CZ[q])] == 0, 2:Q); lw = (h = (nz - (b - a))/2; e = mod(k - .5 - S*(i - .5) - a + h, nz) - h; e*co < W/2 ? 1 : 2); n = lw == 1 ? (-S*co, co) : (S*co, -co); near[c] = fc(clamp(ceil(Int, i - .5 - dist[c]*n[1]), i - 9, i + 9), j, lw)
        flag[c] = haskey(got, c) || solid ? 0x02 : mix > 0 && dist[c] < min(3mix, 7.8) ? UInt8(2 + clamp(round(Int, 32dist[c]), 1, 253)) : 0x01; end
    wc = findall(==(0x02), flag); nw = length(wc); wth = ones(Q, nw); cp = zeros(Int32, 20, nw); cs = Int32[]; cw = Float64[]; worst = 0.; cr = P3[]; iw = zeros(Int32, N); iw[wc] .= 1:nw; wr = zeros(3, Q, nw); lsw = zeros(3, Q, nw)
    for (w, c) in enumerate(wc); i = (c - 1) % nx + 1; j = ((c - 1) ÷ nx) % ny + 1; k = (c - 1) ÷ (nx*ny) + 1; G = get(got, c, Tuple{Int,Int,Float64,P3}[]); cp[1, w] = length(cs) + 1
        for q in 1:Q; t = sum(g[3] for g in G if g[1] == q; init=0.); up = P[L(i - CX[q], mod1(j - CY[q], ny), k - CZ[q])]; worst = max(worst, abs(P[c] - t - min(up, P[c]))); th = t == 0 ? 1. : up == 0 ? 0. : 1 - t/P[c]; wth[q, w] = th; for g in G; g[1] == q || continue; push!(cs, g[2]); push!(cw, g[3]/t*(1 - th)); push!(cr, g[4]); end; o = L(i - CX[q], mod1(j - CY[q], ny), k - CZ[q]); if th > 0 && P[o] > P[c] + 1e-9; iw[o] > 0 || error("a cell without a gradient"); wr[:, q, w] .= loc(c) .- loc(o); end; cp[q+1, w] = length(cs) + 1; end
        A = zeros(3, 3); for q in 2:Q; o = L(i + CX[q], mod1(j + CY[q], ny), k + CZ[q]); P[o] > 0 || continue; r = collect((CX[q], CY[q], CZ[q]) .+ loc(o) .- loc(c)); z = P[o]/sum(abs2, r); A .+= z .* r .* r'; lsw[:, q, w] .= z .* r; end; lsw[:, :, w] .= A \ lsw[:, :, w]; end; for e in eachindex(fr); fr[e] = (fr[e][1:3]..., iw[Int(fr[e][4])]); end
    worst < 1e-8 || error("the volumes do not add up: $worst")
    f = zeros(T, N*Q); u = zeros(T, 4N)
    for c in 1:N; P[c] > 0 || continue; v = T.(u0(ctr[1, c], ctr[2, c], ctr[3, c])); q = populations(zero(T), one(T), v..., ntuple(_ -> zero(T), 6), zero(T)); for m in 1:Q; f[c+N*(m-1)] = q[m]; end; u[c], u[c+N], u[c+2N] = v; end
    us = zeros(T, 3, ns); for s in 1:ns, m in 1:8, d in 1:3; us[d, s] += T(wsw[m, s])*u[ws[m, s]+(d-1)*N]; end
    up(x) = (z = KernelAbstractions.allocate(backend, eltype(x), size(x)); copyto!(z, x); z); p = Par{T}(nx, ny, nz, sh, nu, sigma, given === nothing ? Dict(:none => 0, :wale => 1, :vreman => 2)[sgs] : 3, csgs, F..., stress != (0., 0.) ? 6 : friction ? 4 : 5, tf, mix, sw)
    State{T,typeof(up(f)),typeof(up(flag)),typeof(up(near)),typeof(up(us))}(p, N, nw, ns, up(f), up(f), up(u), up(u), up(flag), up(near), up(fill(T(1e-3), ns)), up(zeros(T, 3, ns)), up(us), up(zeros(T, 10, ns)), up(fp), up(fi), up(T.(fw)), up(fq), up(T.(sn)), up(ws), up(T.(wsw)), up(T.(wys)), up(Int32.(wc)), up(T.(wth)), up(cp), up(cs), up(T.(cw)), up(T.(max.(dist[wc], .05))), P, dist, backend, 0, bulk!(backend), facet!(backend), wall!(backend), grad!(backend), up(zeros(T, 9, nw)), up(zeros(T, 12, ns)), up(T.(lsw)), up(T[r[d] for d in 1:4, r in fr]), up(T.(fv)), up(T[r[d] for d in 1:3, r in cr]), up(iw), up(T.(wr)), up(given === nothing ? zeros(T, 1) : T[dist[c] > 0 ? given(dist[c]) : 0 for c in 1:N]))
end
function step!(s::State, n=1)
    for _ in 1:n
        s.p.sw > 0 && s.kg(s.gw, s.ua, s.wc, s.lw, s.p, s.N; ndrange=s.nw)
        s.kf(s.gs, s.wut, s.wm, s.us, s.sg, s.gw, s.fr, s.fv, s.fa, s.ua, s.fp, s.fi, s.fw, s.fq, s.sn, s.ws, s.wsw, s.wys, s.p, s.N; ndrange=s.ns)
        s.kb(s.fb, s.ub, s.fa, s.ua, s.flag, s.near, s.wut, s.nt, s.p, s.N; ndrange=s.N); s.kw(s.fb, s.ub, s.fa, s.ua, s.gs, s.wut, s.wc, s.wth, s.cp, s.cs, s.cw, s.wd, s.near, s.gw, s.sg, s.cr, s.iw, s.wr, s.nt, s.p, s.N; ndrange=s.nw)
        s.fa, s.fb = s.fb, s.fa; s.ua, s.ub = s.ub, s.ua; s.step += 1
    end; KernelAbstractions.synchronize(s.be); s
end
mass(s::State) = (f = Array(s.fa); sum(s.vol[c]*sum(Float64(f[c+q*s.N]) for q in 0:Q-1) for c in 1:s.N if s.vol[c] > 0) + sum(s.vol))
momentum(s::State) = (f = Array(s.fa); ntuple(d -> sum(s.vol[c]*sum(Float64(f[c+(q-1)*s.N])*(CX, CY, CZ)[d][q] for q in 1:Q) for c in 1:s.N if s.vol[c] > 0), 3))
end
