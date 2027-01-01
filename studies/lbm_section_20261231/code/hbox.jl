# hbox.jl: the box solver of step 1 (vbox.jl, box.jl, code v27, unchanged beside this file) for a channel between two CURVED walls that do not change along the span, with inflow and outflow. See PLAN.md.
# x along the stream, y along the span (periodic), z up. The lower wall is the line zl[1:nx+1] (height at x = 0, 1 ... nx, in cells), the upper one zu; one flat facet for each column and row of cells; slopes below 1. All wall tables hold one row of cells (they are the same for every row), so they stay small.
# The wall is that of vbox.jl: every cell holds its fluid volume, facets collect the particles that reach them and send the same mass back, sliding so that the fluid loses exactly the law's friction. New here: at a bend of the wall the volumes swept by neighbouring facets overlap or leave a gap; what a cell gives to the wall is therefore its volume less what passes on to the next cell, both cut exactly, and is shared among the facets in proportion to their swept volumes. Mass is kept and fluid at rest stays at rest.
# sp = 1: the parts of a cut cell also carry the change of pressure across the cell.
# top: extra viscosity (cells^2 a step) in the cells at a wall without friction. Nothing else damps the flow there (no friction, no mixing length), and in thin cut cells a disturbance then grows until the run fails (29 December).
# thin: the least distance from the wall (cells) with which the mixing length of a wall cell is formed. A thin cut cell on a wall with friction lies at nearly none, mixes nothing and fails the same way.
# slim: extra viscosity (cells^2 a step) of thin cut cells: all of it in a cell with next to no fluid, none from half full up. The friction of the wall is set at the facets, so it does not change; what changes is only how a thin cell passes momentum on.
# ex (State): extra friction along the wall for each column of facets, in box units, renewed from outside (law.jl) for a layer that is not in balance; zero: none, and the same numbers as without it.
# open: a patch of finer cells (patch.jl): the walls go on level beyond both ends instead of repeating; the two outer columns at each end are filled from outside. With ends = true: a box of its own whose walls need not end as high as they begin (section of a wing, 1 January 2027).
# r2(x, z): density (over the mean) at the start; nothing: none, as before. The inflow's slow mean (dm) starts from it too.
# pt (State): density (over the mean) that the calming zone and, in a box of its own with open = true, the last column hold at each height: the pressure of the surrounding flow. Zero: as before.
# friction, stress: a pair (lower, upper wall), or a function (wall, column) -> Bool, number. vm (State): mean speed up the height at the inflow.
# soft: 1 lets pressure waves leave through the inflow: its speed along the stream gives way to the density's departure from its own slow mean (rate rin a step) as in a wave running out, u = given - soft*cs*(density - mean). 0: the given speeds are kept and every wave is thrown back into the box.
module HBox
using KernelAbstractions, Printf, LinearAlgebra
include("vbox.jl"); using .VBox: cut, sweep, dot3, cross3, dfq, P3; using .VBox.LBMBox: ISO, populations, moments, pineq, collide, subgrid, pfd_of, near_wall, utau_of, uplus, at, Q, CX, CY, CZ, WT, OPP
const MD = 12                                                                                        # directions a facet may hold
struct Par{T}; nx::Int32; ny::Int32; nz::Int32; ns::Int32; nw::Int32; nu::T; sigma::T; sgs::Int32; csgs::T; Fx::T; Fy::T; Fz::T; tf::T; hm::T; sw::T; sp::T; soft::T; rin::T; ani::T; end
# A further stress of the eddies the cells do not hold, for which an eddy viscosity has no place: Ca (S R - R S), S and R the strain and the spin, in cells (Zhou and Bae, J. Fluid Mech. 1038, A50, 2026). It turns the stress (more along the stream, less across it) and takes no energy.
# With G the slopes of the speeds (g: along x, y, z, each of the three speeds) it is Ca/2 (G'G - GG'). It enters as part of the equilibrium's second moments: cp = what the collision leaves of it
@inline function spin_stress(g::NTuple{9,T}, ca::T) where T
    c = ca/T(2); (c*((g[1]*g[1] + g[2]*g[2] + g[3]*g[3]) - (g[1]*g[1] + g[4]*g[4] + g[7]*g[7])), c*((g[4]*g[4] + g[5]*g[5] + g[6]*g[6]) - (g[2]*g[2] + g[5]*g[5] + g[8]*g[8])), c*((g[7]*g[7] + g[8]*g[8] + g[9]*g[9]) - (g[3]*g[3] + g[6]*g[6] + g[9]*g[9])),
        c*((g[1]*g[4] + g[2]*g[5] + g[3]*g[6]) - (g[1]*g[2] + g[4]*g[5] + g[7]*g[8])), c*((g[1]*g[7] + g[2]*g[8] + g[3]*g[9]) - (g[1]*g[3] + g[4]*g[6] + g[7]*g[9])), c*((g[4]*g[7] + g[5]*g[8] + g[6]*g[9]) - (g[2]*g[3] + g[5]*g[6] + g[8]*g[9]))); end
@inline dfs(q, a::NTuple{6,T}) where T = T(WT[q])*T(4.5)*(T(CX[q]^2)*a[1] + T(CY[q]^2)*a[2] + T(CZ[q]^2)*a[3] + T(2)*(T(CX[q]*CY[q])*a[4] + T(CX[q]*CZ[q])*a[5] + T(CY[q]*CZ[q])*a[6]))
# the corrections of a particle's number for a change of speed (d) and density (dr), from the direction's own numbers instead of its place in a table
@inline dfc(cx::T, cy::T, cz::T, wt::T, is::T, u, d) where T = T(3)*wt*((cx*d[1] + cy*d[2] + cz*d[3])*(one(T) + T(3)*(cx*u[1] + cy*u[2] + cz*u[3])) - (u[1]*d[1] + u[2]*d[2] + u[3]*d[3])) + (ISO ? is*((one(T) - cx*cx)*u[1]*d[1] + (one(T) - cy*cy)*u[2]*d[2] + (one(T) - cz*cz)*u[3]*d[3]) : zero(T))
@inline iso(q) = CX[q]^2 + CY[q]^2 + CZ[q]^2 == 2 ? 1/12 : -1/6
@inline dfcp(cx::T, cy::T, cz::T, wt::T, u, dr) where T = wt*dr*(one(T) + T(3)*(cx*u[1] + cy*u[2] + cz*u[3]))
@inline wrap32(r::Int32, n::Int32) = r < one(Int32) ? r + n : r > n ? r - n : r
@inline row(ik, dj, j, nx, ny) = (r = j + Int(dj); r < 1 && (r += ny); r > ny && (r -= ny); Int(ik) + nx*(r - 1))      # cell of the table (named in the first row) in row j + dj
@inline wrap(r, ny) = r < 1 ? r + ny : r > ny ? r - ny : r
@inline gdr(gw, w, x, y, z) = @inbounds (gw[w, 1]*x + gw[w, 5]*y + gw[w, 9]*z, gw[w, 2]*x + gw[w, 6]*y + gw[w, 10]*z, gw[w, 3]*x + gw[w, 7]*y + gw[w, 11]*z)
@inline gdp(gw, w, x, y, z) = @inbounds gw[w, 4]*x + gw[w, 8]*y + gw[w, 12]*z
@inline dfp(q, u, dr, ::Type{T}) where T = T(WT[q])*dr*(one(T) + T(3)*(T(CX[q])*u[1] + T(CY[q])*u[2] + T(CZ[q])*u[3]))

# the neighbours' offsets: one comparison a side instead of six a direction; 32-bit places (19 N must stay below 2^31: 113 million cells a box)
@inline offs(i::Int32, n::Int32, d::Int32) = (ifelse(i == n, (one(Int32) - n)*d, d), ifelse(i == one(Int32), (n - one(Int32))*d, -d))
@inline from(q, x, y, z) = (@inbounds (CX[q] == 1 ? x[2] : CX[q] == -1 ? x[1] : zero(Int32)) + (CY[q] == 1 ? y[2] : CY[q] == -1 ? y[1] : zero(Int32)) + (CZ[q] == 1 ? z[2] : CZ[q] == -1 ? z[1] : zero(Int32)))
@inline onto(q, x, y, z) = (@inbounds (CX[q] == 1 ? x[1] : CX[q] == -1 ? x[2] : zero(Int32)) + (CY[q] == 1 ? y[1] : CY[q] == -1 ? y[2] : zero(Int32)) + (CZ[q] == 1 ? z[1] : CZ[q] == -1 ? z[2] : zero(Int32)))
@inline quot(a::Int32, b::Int32) = Core.Intrinsics.sdiv_int(a, b)
@kernel function bulk!(fb, ub, @Const(fa), @Const(ua), @Const(flag), @Const(near), @Const(wut), @Const(so), @Const(pt), p::Par{T}, N::Int32) where T
    c64 = @index(Global, Linear)
    c = c64 % Int32; o1 = one(Int32); nx, ny, nz = p.nx, p.ny, p.nz; c0 = c - o1; r = quot(c0, nx); i = c0 - r*nx + o1; l = quot(r, ny); j = r - l*ny + o1; k = l + o1
    @inbounds fl = flag[i, k]
    @inbounds if fl == 0x01 || fl > 0x02
        x = offs(i, nx, o1); y = offs(j, ny, nx); z = offs(k, nz, nx*ny); N2 = N + N; N3 = N2 + N
        f = Base.Cartesian.@ntuple 19 q -> fa[c + from(q, x, y, z) + N*(q - 1)%Int32]
        xp = c + x[1]; xm = c + x[2]; yp = c + y[1]; ym = c + y[2]; zp = c + z[1]; zm = c + z[2]; h = T(0.5)
        g = (h*(ua[xp] - ua[xm]), h*(ua[xp+N] - ua[xm+N]), h*(ua[xp+N2] - ua[xm+N2]), h*(ua[yp] - ua[ym]), h*(ua[yp+N] - ua[ym+N]), h*(ua[yp+N2] - ua[ym+N2]), h*(ua[zp] - ua[zm]), h*(ua[zp+N] - ua[zm+N]), h*(ua[zp+N2] - ua[zm+N2]))
        nr = near[i, k] % Int32; tau = T(3)*(p.nu + so[2, i] + subgrid(p.sgs, g, p.csgs) + near_wall(fl, g, p.hm, nr > zero(Int32) ? wut[nr + p.ns*(j - o1)] : zero(T))) + h
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, p.sigma, pfd_of(g, one(T), tau), (p.Fx, p.Fy, p.Fz)); s = so[1, i]*(dv - pt[k]); u = (ux, uy, uz)
        if p.ani != zero(T); e = spin_stress(g, p.ani*(one(T) + dv)*(one(T) - (one(T) - one(T)/tau)*p.sigma)); out = Base.Cartesian.@ntuple 19 q -> out[q] + dfs(q, e); end
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)%Int32] = out[q] - dfp(q, u, s, T)
        ub[c] = ux; ub[c+N] = uy; ub[c+N2] = uz; ub[c+N3] = dv - s
    end
end
# gradients of the speeds and of the density in the wall cells, by least squares over the neighbours' centroids
@kernel function grad!(gw, @Const(ua), @Const(wi), @Const(wk), @Const(lw), p::Par{T}, N::Int32) where T
    w64, j64 = @index(Global, NTuple)
    @inbounds begin
        w = w64 % Int32; j = j64 % Int32; o1 = one(Int32); nx, ny, nz = p.nx, p.ny, p.nz; i = wi[w]; k = wk[w]; c = i + nx*(j - o1 + ny*(k - o1)); N2 = N + N; N3 = N2 + N; ox = offs(i, nx, o1); oy = offs(j, ny, nx); oz = offs(k, nz, nx*ny); a1 = ua[c]; a2 = ua[c+N]; a3 = ua[c+N2]; a4 = ua[c+N3]; W = w + p.nw*(j - o1)
        Base.Cartesian.@nexprs 12 m -> g_m = zero(T)
        Base.Cartesian.@nexprs 18 n -> begin; x = lw[w, 1, n+1]; y = lw[w, 2, n+1]; z = lw[w, 3, n+1]
            if !(x == zero(T) && y == zero(T) && z == zero(T)); o = c + onto(n+1, ox, oy, oz); d1 = ua[o] - a1; d2 = ua[o+N] - a2; d3 = ua[o+N2] - a3; d4 = ua[o+N3] - a4
                g_1 += x*d1; g_2 += x*d2; g_3 += x*d3; g_4 += x*d4; g_5 += y*d1; g_6 += y*d2; g_7 += y*d3; g_8 += y*d4; g_9 += z*d1; g_10 += z*d2; g_11 += z*d3; g_12 += z*d4; end; end
        Base.Cartesian.@nexprs 12 m -> gw[W, m] = (m % 4 == 0 ? p.sp : p.sw)*g_m
    end
end
# one facet: what reaches it, the law's friction at the sampled speed, and what leaves. sn: normal (3), two directions along the wall (6), inverse of the sliding speed's matrix (3), area, friction yes (1) or no (0), given stress along the first direction (used if sn[14] = 2), mean of the directions along the wall, weighted by what reaches the facet (2; zero on a straight wall): every direction is counted from it, so that at a bend the sliding adds no mass and an even pressure does not push along the wall
@kernel function facet!(gs, wut, wm, sg, @Const(gw), @Const(fa), @Const(ua), @Const(fp), @Const(fi), @Const(fj), @Const(fg), @Const(fw), @Const(fr), @Const(fv), @Const(fo), @Const(fc), @Const(fcn), @Const(sn), @Const(ws), @Const(wsw), @Const(ex), p::Par{T}, sample::T, N::Int32) where T
    s64, j64 = @index(Global, NTuple)
    @inbounds begin
        s = s64 % Int32; j = j64 % Int32; o1 = one(Int32); nx, ny, nw = p.nx, p.ny, p.nw; N2 = N + N; S = s + p.ns*(j - o1); b1 = (sn[s, 4], sn[s, 5], sn[s, 6]); b2 = (sn[s, 7], sn[s, 8], sn[s, 9]); r1 = zero(T); r2 = zero(T); kind = sn[s, 14]
        if kind == one(T)
            v1 = zero(T); v2 = zero(T); v3 = zero(T); Base.Cartesian.@nexprs 4 m -> (o = ws[s, m] + nx*(j - o1); z = wsw[s, m]; v1 += z*ua[o]; v2 += z*ua[o+N]; v3 += z*ua[o+N2])
            w1 = v1*b1[1] + v2*b1[2] + v3*b1[3]; w2 = v1*b2[1] + v2*b2[2] + v3*b2[3]; U = sqrt(w1*w1 + w2*w2) + T(1e-12); ut = utau_of(U, sample, p.nu, wut[S]); wut[S] = ut; r1 = -ut*ut*w1/U; r2 = -ut*ut*w2/U; if ex[s] != zero(T); r1 -= ex[s]; wut[S] = max(ut, sqrt(abs(r1))); end
        elseif kind == T(2); r1 = -sn[s, 15]; end
        wm[1, S] = -r1; wm[2, S] = -r2; t1 = sn[s, 16]; t2 = sn[s, 17]
        Base.Cartesian.@nexprs 15 d -> a_d = zero(T)
        e = fp[s, 1]
        for m in o1:Int32(MD); e2 = fp[s, m+o1]; e < e2 || break; cx = fc[s, m, 1]; cy = fc[s, m, 2]; cz = fc[s, m, 3]; wt = fc[s, m, 4]; is = fc[s, m, 5]; of = fo[s, m]; g = zero(T)
            while e < e2; r = wrap32(j + fj[e], ny) - o1; o = fi[e] + nx*r; G = fg[e] + nw*r; v = fv[e]; x = fr[e, 1]; y = fr[e, 2]; z = fr[e, 3]; u = (ua[o], ua[o+N], ua[o+N2])
                Base.Cartesian.@nexprs 12 d -> (h_d = gw[G, d]; a_d += v*h_d)
                a_13 += v*u[1]; a_14 += v*u[2]; a_15 += v*u[3]
                g += fw[e]*(fa[o + of] + dfc(-cx, -cy, -cz, wt, is, u, (h_1*x + h_5*y + h_9*z, h_2*x + h_6*y + h_10*z, h_3*x + h_7*y + h_11*z)) + dfcp(-cx, -cy, -cz, wt, u, h_4*x + h_8*y + h_12*z)); e += o1; end
            gs[S, m] = g; a = T(2)*fcn[s, m]*g; r1 -= a*(cx*b1[1] + cy*b1[2] + cz*b1[3] - t1); r2 -= a*(cx*b2[1] + cy*b2[2] + cz*b2[3] - t2); end
        Base.Cartesian.@nexprs 15 d -> sg[S, d] = a_d
        x1 = sn[s, 10]*r1 + sn[s, 11]*r2; x2 = sn[s, 11]*r1 + sn[s, 12]*r2; x = x1*b1[1] + x2*b2[1]; y = x1*b1[2] + x2*b2[2]; z = x1*b1[3] + x2*b2[3]; a = x1*t1 + x2*t2
        for m in o1:Int32(MD); fp[s, m] < fp[s, m+o1] || break; gs[S, m] += T(6)*fc[s, m, 4]*(fc[s, m, 1]*x + fc[s, m, 2]*y + fc[s, m, 3]*z - a); end
    end
end
# one cell cut by a wall or next to one: what comes from the neighbours by its share (wth), and from the facets (cp: entries by direction; cs: place in gs; cj: row of the facet; cw: share; cr: distance from the facet's mean point)
@kernel function wall!(fb, ub, @Const(fa), @Const(ua), @Const(gs), @Const(wut), @Const(wi), @Const(wk), @Const(wth), @Const(cp), @Const(cs), @Const(cm), @Const(cj), @Const(cw), @Const(cr), @Const(wd), @Const(wx), @Const(wnr), @Const(gw), @Const(sg), @Const(wg), @Const(wr), @Const(so), @Const(pt), p::Par{T}, N::Int32) where T
    w64, j64 = @index(Global, NTuple)
    @inbounds begin
        w = w64 % Int32; j = j64 % Int32; o1 = one(Int32); nx, ny, nz, ns, nw = p.nx, p.ny, p.nz, p.ns, p.nw; i = wi[w]; k = wk[w]; c = i + nx*(j - o1 + ny*(k - o1)); N2 = N + N; N3 = N2 + N; ox = offs(i, nx, o1); oy = offs(j, ny, nx); oz = offs(k, nz, nx*ny); e = cp[w, 1]
        Base.Cartesian.@nexprs 19 q -> begin; t = wth[w, q]; a = zero(T); cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); wt = T(WT[q]); is = T(iso(q))
            if t > zero(T); o = c + from(q, ox, oy, oz); a = fa[o + N*(q - 1)%Int32]; G = wg[w, q]; if G > zero(Int32); G += nw*(wrap32(j - CY[q]%Int32, ny) - o1); u = (ua[o], ua[o+N], ua[o+N2]); x = wr[w, 1, q]; y = wr[w, 2, q]; z = wr[w, 3, q]; a += dfc(cx, cy, cz, wt, is, u, gdr(gw, G, x, y, z)) + dfcp(cx, cy, cz, wt, u, gdp(gw, G, x, y, z)); end; a *= t; end
            e2 = cp[w, q+1]; while e < e2; S = cs[e] + ns*(wrap32(j + cj[e], ny) - o1); u = (sg[S, 13], sg[S, 14], sg[S, 15]); x = cr[e, 1]; y = cr[e, 2]; z = cr[e, 3]; a += cw[e]*(gs[S, cm[e]] + dfc(cx, cy, cz, wt, is, u, gdr(sg, S, x, y, z)) + dfcp(cx, cy, cz, wt, u, gdp(sg, S, x, y, z))); e += o1; end; f_q = a; end
        f = Base.Cartesian.@ntuple 19 f
        d = wd[w]; nr = wnr[w]; ut = nr > zero(Int32) ? wut[nr + ns*(j - o1)] : zero(T); l = p.hm > zero(T) ? T(0.4)*d*exp(-T(2)*(d/p.hm)^2)*ut : zero(T); l += wx[w]; tau = T(3)*(p.nu + so[2, i] + l) + T(0.5); a0 = ntuple(_ -> zero(T), Val(6))
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, one(T), a0, (p.Fx, p.Fy, p.Fz)); s = so[1, i]*(dv - pt[k]); uc = (ux, uy, uz)
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)%Int32] = out[q] - dfp(q, uc, s, T)
        ub[c] = ux; ub[c+N] = uy; ub[c+N2] = uz; ub[c+N3] = dv - s
    end
end
# inflow (first column): given speeds um + up, density of the next column; outflow (last column): copy of the one before.
# own: the inflow's density is dn, renewed from outside (the surrounding flow's pressure profile at the level of the box): copied from the cells behind it, which are coarse and wrong in a thin layer, it sucked fluid to the wall and made a jet over the layer
# own (a box of its own whose walls do not repeat): two columns at each end, for the facets of the outermost one lack what would come from beyond the end and would take fluid from the next cell (a drain at each corner, 1 January 2027); the outflow keeps the speeds and stresses of the last free column and has the density pt
@kernel function ends!(fb, ub, dm, @Const(um), @Const(vm), @Const(up), @Const(flag), @Const(pt), @Const(dn), own::Bool, nup, p::Par{T}, N) where T
    j, k = @index(Global, NTuple)
    @inbounds begin
        nx, ny = Int(p.nx), Int(p.ny); a = 1 + nx*(j - 1 + ny*(k - 1)); z = zero(T); w = own ? 2 : 1
        if flag[1, k] != 0x00; dv = ub[a+w+3N]; f1 = z; f2 = z; f3 = vm[k]; if k <= nup; f1 = up[j, k, 1]; f2 = up[j, k, 2]; f3 += up[j, k, 3]; end; ux = um[k] + f1; if p.soft > z; m = dm[j, k]; m += p.rin*(dv - m); dm[j, k] = m; ux -= p.soft*sqrt(one(T)/T(3))*(dv - m); end; own && (dv = dn[k])
            o = populations(dv, one(T) + dv, ux, f2, f3, (z, z, z, z, z, z), z)
            for d in 0:w-1; flag[1+d, k] != 0x00 || continue; c = a + d; Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = o[q]; ub[c] = ux; ub[c+N] = f2; ub[c+2N] = f3; ub[c+3N] = dv; end; end
        b = a + nx - 1
        if !own; if flag[nx, k] != 0x00; Base.Cartesian.@nexprs 19 q -> fb[b + N*(q - 1)] = fb[b - 1 + N*(q - 1)]; Base.Cartesian.@nexprs 4 q -> ub[b + N*(q - 1)] = ub[b - 1 + N*(q - 1)]; end
        elseif flag[nx, k] != 0x00 || flag[nx-1, k] != 0x00; e = flag[nx-2, k] != 0x00 ? b - 2 : flag[nx-2, k-1] != 0x00 ? b - 2 - nx*ny : b - 2 + nx*ny
            f = Base.Cartesian.@ntuple 19 q -> fb[e + N*(q - 1)]; dv, mx, my, mz, P = moments(f); h = one(T)/(one(T) + dv); u1 = mx*h; u2 = my*h; u3 = mz*h; r = pt[k]; o = populations(r, one(T) + r, u1, u2, u3, pineq(dv, one(T) + dv, u1, u2, u3, P), one(T))
            for d in 0:1; flag[nx-d, k] != 0x00 || continue; c = b - d; Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = o[q]; ub[c] = u1; ub[c+N] = u2; ub[c+2N] = u3; ub[c+3N] = r; end; end
    end
end
@kernel function init!(fa, ua, @Const(u2), @Const(r2), @Const(flag), @Const(noise), nn, p::Par{T}, N) where T
    i, j, k = @index(Global, NTuple)
    @inbounds begin; nx, ny = Int(p.nx), Int(p.ny); c = i + nx*(j - 1 + ny*(k - 1)); z = zero(T); l = flag[i, k] != 0x00; r(m) = noise[(i*7 + j*131 + k*1009 + m*7919) % nn + 1]
        a = l ? u2[4, i, k] : z; ux = l ? u2[1, i, k] + a*r(1) : z; uy = l ? u2[2, i, k] + a*r(2) : z; uz = l ? u2[3, i, k] + a*r(3) : z
        r0 = l ? r2[i, k] : z; o = l ? populations(r0, one(T) + r0, ux, uy, uz, (z, z, z, z, z, z), z) : ntuple(_ -> z, Val(Q)); Base.Cartesian.@nexprs 19 q -> fa[c + N*(q - 1)] = o[q]; ua[c] = ux; ua[c+N] = uy; ua[c+2N] = uz; ua[c+3N] = r0; end
end
# sums over the span, for the averages: u v w p uu vv ww uw
@kernel function tally!(st, @Const(ua), @Const(flag), p::Par{T}, N) where T
    i, k = @index(Global, NTuple)
    @inbounds if flag[i, k] != 0x00
        nx, ny = Int(p.nx), Int(p.ny); Base.Cartesian.@nexprs 8 m -> s_m = zero(T)
        for j in 1:ny; c = i + nx*(j - 1 + ny*(k - 1)); u = ua[c]; v = ua[c+N]; w = ua[c+2N]; s_1 += u; s_2 += v; s_3 += w; s_4 += ua[c+3N]; s_5 += u*u; s_6 += v*v; s_7 += w*w; s_8 += u*w; end
        Base.Cartesian.@nexprs 8 m -> st[i, k, m] += s_m/T(ny)
    end
end
@kernel function tallyw!(sf, @Const(wm), p::Par{T}) where T; s = @index(Global, Linear); a = zero(T); b = zero(T); @inbounds begin; for j in 1:Int(p.ny); a += wm[1, s + Int(p.ns)*(j - 1)]; end; sf[s] += a/T(p.ny); end; end

mutable struct State{T}; p::Par{T}; N::Int; fa; fb; ua; ub; flag; near; wut; wm; gs; sg; gw; tab; so; dm; um; up; nup::Int; st; sf; nst::Int; vol::Matrix{Float64}; dist::Matrix{Float64}; loc::Array{Float64,3}; be; step::Int; k; sample::T; zl::Vector{Float64}; zu::Vector{Float64}; ends::Bool; ex; vm; pt; own::Bool; dn; end

"""
    setup(; nx, ny, nz, zl, zu, nu, friction=(true, false), u2=(x, z) -> (u, v, w, noise), ends=false, um, nup, sponge=(1, nx) -> 0 ...)
"""
function setup(; nx, ny, nz, zl, zu, nu, F=(0., 0., 0.), friction=(true, false), stress=(0., 0.), sample=3.5, tf=1., sgs=:wale, csgs=0.5, sigma=1., mix=2., sw=1., sp=1., top=0., thin=.05, ani=0., slim=0., soft=0., rin=0., open=false, u2=(x, z) -> (0., 0., 0., 0.), ends=false, um=nothing, vm=nothing, pt=nothing, r2=nothing, nup=1, sponge=x -> (0., 0.), backend=CPU(), T=Float32, small=1e-3, quiet=true)
    N = nx*ny*nz; length(zl) == length(zu) == nx + 1 || error("wall lines of $(nx + 1) points"); open || abs(zl[1] - zl[end]) < 1e-9 && abs(zu[1] - zu[end]) < 1e-9 || error("the walls must end as high as they begin"); H(lw) = lw == 1 ? zl : zu
    hgt(lw, i) = open && i < 1 ? (H(lw)[1], H(lw)[1]) : open && i > nx ? (H(lw)[nx+1], H(lw)[nx+1]) : (ii = mod1(i, nx); (H(lw)[ii], H(lw)[ii+1])); function plane(lw, i); a, b = hgt(lw, i); S = b - a; c = 1/sqrt(1 + S^2); n = lw == 1 ? (-S*c, 0., c) : (S*c, 0., -c); n, dot3(n, (i - 1., 0., a)); end
    pls = Dict((lw, i) => plane(lw, i) for lw in 1:2, i in -2:nx+3); both(i, k) = [pls[(lw, i)] for lw in 1:2 if (a = hgt(lw, i); lw == 1 ? max(a...) > k - 3 : min(a...) < k + 2)]
    P = zeros(nx, nz); C = zeros(3, nx, nz); for k in 1:nz, i in 1:nx; V, c = cut((i - 1., 0., k - 1.), both(i, k)); V < small && (V = 0.); V > 1 - 1e-12 && (V = 1.; c = (i - .5, .5, k - .5)); P[i, k] = V; C[:, i, k] .= V > 0 ? c .- (i - 1., 0., k - 1.) : (.5, .5, .5); end
    all(P[:, 1:2] .== 0) && all(P[:, nz-1:nz] .== 0) || error("two layers of wall are needed below and above"); I2(i) = open ? clamp(i, 1, nx) : mod1(i, nx); K2(k) = mod1(k, nz); cell(i, k) = I2(i) + nx*ny*(k - 1); Pa(i, k) = P[I2(i), K2(k)]; lo(i, k) = (C[1, I2(i), K2(k)], C[2, I2(i), K2(k)], C[3, I2(i), K2(k)])
    # the volume each cell takes over from its neighbour in direction q, its centroid, and what is left for the wall
    ns = 2nx; pr = [(cx, cz) for cx in -1:1, cz in -1:1][:]; pq = [findfirst(==((CX[q], CZ[q])), pr) for q in 1:Q]; band = [k for k in 1:nz if any(i -> 0 < P[i, k] < 1 || P[i, k] == 0, 1:nx) || any(i -> Pa(i, k - 1) < 1 || Pa(i, k + 1) < 1, 1:nx)]
    keep = ones(9, nx, nz); kc = zeros(3, 9, nx, nz); for k in band, i in 1:nx, (m, (cx, cz)) in enumerate(pr); P[i, k] > 0 || continue; (cx, cz) == (0, 0) && (keep[m, i, k] = P[i, k]; kc[:, m, i, k] .= C[:, i, k]; continue); if Pa(i - cx, k - cz) == 0; keep[m, i, k] = 0.; continue; end
        V, c = cut((i - 1., 0., k - 1.), [both(i, k); [(n, d + dot3(n, (float(cx), 0., float(cz)))) for (n, d) in both(i - cx, k - cz)]]); keep[m, i, k] = V < 1e-9 ? 0. : V; V >= 1e-9 && (kc[:, m, i, k] .= c .- (i - 1., 0., k - 1.)); end
    # swept volumes of the facets
    Pc = NamedTuple{(:s, :dj, :v, :c),Tuple{Int,Int,Float64,P3}}; got = Dict{NTuple{3,Int},Vector{Pc}}(); area = zeros(ns)
    for lw in 1:2, i in 1:nx; s = i + (lw - 1)*nx; n, _ = pls[(lw, i)]; a, b = hgt(lw, i); S = b - a; p0 = (i - 1., 0., a); e1 = (1., 0., S); e2 = (0., 1., 0.); area[s] = sqrt(1 + S^2)
        for q in 2:Q; c = (Float64(CX[q]), Float64(CY[q]), Float64(CZ[q])); dot3(c, n) > 1e-9 || continue; pl = sweep(p0, e1, e2, c); cor = [p0 .+ x .* e1 .+ y .* e2 .+ w .* c for x in 0:1, y in 0:1, w in 0:1][:]; r(d) = floor(Int, minimum(p[d] for p in cor) + 1e-9):ceil(Int, maximum(p[d] for p in cor) - 1e-9) - 1
            for z in r(3), y in r(2), x in r(1); open && !(1 <= x + 1 <= nx) && continue; Pa(x + 1, z + 1) > 0 || continue; v, cv = cut((float(x), float(y), float(z)), [pl; both(x + 1, z + 1)]); v > 1e-9 && push!(get!(got, (I2(x + 1), z + 1, q), Pc[]), (s=s, dj=y, v=v, c=cv .- (float(x), float(y), float(z)))); end; end; end
    far = 0.; for k in band, i in 1:nx, q in 2:Q; P[i, k] > 0 || continue; t = P[i, k] - keep[pq[q], i, k]; g = get(got, (i, k, q), Pc[]); if t < 1e-9; delete!(got, (i, k, q)); continue; end
        if isempty(g); lw = k - .5 < (zl[i] + zu[i])/2 ? 1 : 2; g = [(s=i + (lw - 1)*nx, dj=0, v=t, c=lo(i, k))]; far = max(far, t); end
        z = t/sum(e.v for e in g); v = [z*e.v for e in g]; want = (P[i, k] .* lo(i, k) .- keep[pq[q], i, k] .* Tuple(kc[:, pq[q], i, k])) ./ t; sh = want .- reduce((a, b) -> a .+ b, [v[m] .* e.c for (m, e) in enumerate(g)]) ./ t; got[(i, k, q)] = [(s=e.s, dj=e.dj, v=v[m], c=e.c .+ (sh[1], sh[2]*0, sh[3])) for (m, e) in enumerate(g)]; end
    quiet || println("largest volume given to the wall without a facet in reach: $far")
    # distance to the lower or upper wall, nearest facet
    dist = fill(1e9, nx, nz); near = zeros(Int32, nx, nz); fric(lw, i) = friction isa Tuple ? Bool(friction[lw]) : Bool(friction(lw, i)); str(lw, i) = stress isa Tuple ? Float64(stress[lw]) : Float64(stress(lw, i))
    for k in 1:nz, i in 1:nx; P[i, k] > 0 || (dist[i, k] = -1.; continue); x = i - 1 + C[1, i, k]; z = k - 1 + C[3, i, k]; best = 0
        for lw in 1:2; a, b = hgt(lw, i); if (lw == 1 ? z - max(a, b) : min(a, b) - z) > 14; e = (lw == 1 ? z - (a + b)/2 : (a + b)/2 - z); e < dist[i, k] && (dist[i, k] = e; best = 0); continue; end
            for m in -11:11; a, b = hgt(lw, i + m); x0 = i + m - 1.; t = clamp(((x - x0) + (z - a)*(b - a))/(1 + (b - a)^2), 0, 1); e = hypot(x - x0 - t, z - a - t*(b - a)); e < dist[i, k] && (dist[i, k] = e; best = I2(i + m) + (lw - 1)*nx); end; end
        near[i, k] = best > 0 && fric(best > nx ? 2 : 1, best > nx ? best - nx : best) ? best : 0; end
    flag = zeros(UInt8, nx, nz); touched = Set((a[1], a[2]) for a in keys(got)); for k in 1:nz, i in 1:nx; P[i, k] > 0 || continue; flag[i, k] = P[i, k] < 1 || (i, k) in touched || any(q -> Pa(i + CX[q], k + CZ[q]) < 1e-12, 2:Q) ? 0x02 : mix > 0 && near[i, k] > 0 && dist[i, k] < min(3mix, 7.8) ? UInt8(2 + clamp(round(Int, 32dist[i, k]), 1, 253)) : 0x01; end
    W = [(i, k) for k in 1:nz for i in 1:nx if flag[i, k] == 0x02]; nw = length(W); iw = zeros(Int32, nx, nz); for (w, (i, k)) in enumerate(W); iw[i, k] = w; end
    # facet tables
    by = [Dict{Int,Vector{NamedTuple{(:i, :k, :dj, :v, :c),Tuple{Int,Int,Int,Float64,P3}}}}() for _ in 1:ns]; for ((i, k, q), g) in got, e in g; push!(get!(by[e.s], q, valtype(by[e.s])()), (i=i, k=k, dj=e.dj, v=e.v, c=e.c)); end
    fp = zeros(Int32, MD + 1, ns); fq = zeros(Int32, MD, ns); fcn = zeros(MD, ns); fi = Int32[]; fj = Int32[]; fg = Int32[]; fw = Float64[]; fr = P3[]; fv = Float64[]; sn = zeros(17, ns); mid = Dict{NTuple{2,Int},P3}(); slot = Dict{NTuple{2,Int},Int}(); ws = ones(Int32, 4, ns); wsw = zeros(4, ns)
    for s in 1:ns; lw = s > nx ? 2 : 1; i = s - (lw - 1)*nx; n, _ = pls[(lw, i)]; a, b = hgt(lw, i); S = b - a; co = 1/area[s]; b1 = (co, 0., S*co); b2 = (0., 1., 0.); qs = sort(collect(keys(by[s]))); length(qs) <= MD || error("facet $s: $(length(qs)) directions"); K = zeros(2, 2); f0 = 0.; f1 = [0., 0.]; fp[1, s] = length(fi) + 1; e0 = length(fi) + 1
        for m in 1:MD; if m <= length(qs); q = qs[m]; L = by[s][q]; tot = sum(e.v for e in L); fq[m, s] = q; slot[(s, q)] = m; fcn[m, s] = tot/area[s]; t = (CX[q]*b1[1] + CZ[q]*b1[3], Float64(CY[q])); f0 += WT[q]*fcn[m, s]; f1 .+= WT[q]*fcn[m, s] .* t; for u in 1:2, v in 1:2; K[u, v] += 6*WT[q]*fcn[m, s]*t[u]*t[v]; end
                ab(e) = (e.i - i > nx ÷ 2 ? e.i - nx : i - e.i > nx ÷ 2 ? e.i + nx : e.i); mid[(s, q)] = reduce((a, b) -> a .+ b, [e.v .* (e.c .+ (ab(e) - 1., float(e.dj), e.k - 1.)) for e in L]) ./ tot
                for e in L; push!(fi, cell(e.i, e.k)); push!(fj, e.dj); push!(fg, iw[e.i, e.k]); push!(fw, e.v/tot); push!(fr, e.c .- lo(e.i, e.k)); push!(fv, e.v); end; end; fp[m+1, s] = length(fi) + 1; end
        r = e0:length(fi); fv[r] ./= sum(fv[r]); f1 ./= f0; K .-= 6f0 .* f1 .* f1'; iK = inv(K); sn[:, s] .= (n..., b1..., b2..., iK[1, 1], iK[1, 2], iK[2, 2], area[s], str(lw, i) != 0 ? 2. : fric(lw, i) ? 1. : 0., str(lw, i), f1...)
        y = (i - .5, 0., (a + b)/2) .+ sample .* n; o = (floor(Int, y[1] + .5), floor(Int, y[3] + .5)); r = (y[1] + .5 - o[1], y[3] + .5 - o[2]); tot = 0.; for m in 0:3; t = (m & 1, m >> 1); z = (t[1] == 1 ? r[1] : 1 - r[1])*(t[2] == 1 ? r[2] : 1 - r[2]); Pa(o[1] + t[1], o[2] + t[2]) < 1 && (z = 0.); z > 0 && (ws[m+1, s] = cell(o[1] + t[1], o[2] + t[2])); wsw[m+1, s] = z; tot += z; end; tot > .3 || error("sampling point of facet $s in the wall"); wsw[:, s] ./= tot; end
    # cell tables
    wth = ones(Q, nw); cp = zeros(Int32, Q + 1, nw); cs = Int32[]; cj = Int32[]; cw = Float64[]; cr = P3[]; wg = zeros(Int32, Q, nw); wr = zeros(3, Q, nw); lsw = zeros(3, Q, nw)
    for (w, (i, k)) in enumerate(W); cp[1, w] = 1 + length(cs)
        for q in 1:Q; g = get(got, (i, k, q), Pc[]); t = sum(e.v for e in g; init=0.); wth[q, w] = 1 - t/P[i, k]; wth[q, w] < 1e-12 && (wth[q, w] = 0.); for e in g; push!(cs, slot[(e.s, q)] + MD*(e.s - 1)); push!(cj, -e.dj); push!(cw, e.v/P[i, k]); fi0 = e.s > nx ? e.s - nx : e.s; ai = i - fi0 > nx ÷ 2 ? i - nx : fi0 - i > nx ÷ 2 ? i + nx : i; push!(cr, e.c .+ (ai - 1., float(e.dj), k - 1.) .- mid[(e.s, q)]); end; cp[q+1, w] = 1 + length(cs)
            if q > 1 && wth[q, w] > 0; d = Tuple(kc[:, pq[q], i, k]) .- lo(i - CX[q], k - CZ[q]); if maximum(abs, d) > 1e-10; wg[q, w] = iw[I2(i - CX[q]), K2(k - CZ[q])]; wg[q, w] > 0 || error("a cell without a gradient"); wr[:, q, w] .= d; end; end; end
        A = zeros(3, 3); for q in 2:Q; Pa(i + CX[q], k + CZ[q]) > 0 || continue; open && ends && !(1 <= i + CX[q] <= nx) && continue; r = collect((CX[q], CY[q], CZ[q]) .+ lo(i + CX[q], k + CZ[q]) .- lo(i, k)); z = Pa(i + CX[q], k + CZ[q])/sum(abs2, r); A .+= z .* r .* r'; lsw[:, q, w] .= z .* r; end; lsw[:, :, w] .= open && ends ? pinv(A; rtol=1e-6)*lsw[:, :, w] : A \ lsw[:, :, w]; end
    up(x) = (z = KernelAbstractions.allocate(backend, eltype(x), size(x)); copyto!(z, x); z); zer(d...) = (z = KernelAbstractions.allocate(backend, T, d); fill!(z, zero(T)); z); m3(v) = T[r[d] for d in 1:3, r in v]
    p = Par{T}(nx, ny, nz, ns, nw, nu, sigma, Dict(:none => 0, :wale => 1, :vreman => 2)[sgs], csgs, F..., tf, mix, sw, sp, soft, rin, ani); so = zeros(T, 2, nx); for i in 1:nx; so[:, i] .= sponge(i - .5); end
    v2 = zeros(T, 4, nx, nz); for k in 1:nz, i in 1:nx; P[i, k] > 0 && (v2[:, i, k] .= u2(i - 1 + C[1, i, k], k - 1 + C[3, i, k])); end; noise = T.(randn(100003)); v0 = zeros(T, nx, nz); r2 === nothing || for k in 1:nz, i in 1:nx; P[i, k] > 0 && (v0[i, k] = r2(i - 1 + C[1, i, k], k - 1 + C[3, i, k])); end; d0 = zeros(T, ny, nz); for k in 1:nz; d0[:, k] .= v0[1, k]; end; wut = zer(ns*ny); fill!(wut, T(1e-3))
    tr(x) = permutedims(x); N*Q < 2^31 || error("too many cells for 32-bit places"); all(all(diff(findall(>(0), fq[:, s])) .== 1) && fq[1, s] > 0 for s in 1:ns if any(>(0), fq[:, s])) || error("gaps among a facet's directions")
    tab = (fp=up(tr(fp)), fi=up(fi), fj=up(fj), fg=up(fg), fw=up(T.(fw)), fr=up(tr(m3(fr))), fv=up(T.(fv)), fq=up(fq), fcn=up(tr(T.(fcn))), fo=up(Int32[fq[m, s] > 0 ? N*(OPP[fq[m, s]] - 1) : 0 for s in 1:ns, m in 1:MD]), fc=up(T[(q = fq[m, s]; q == 0 ? 0 : (CX[q], CY[q], CZ[q], WT[q], iso(q))[d]) for s in 1:ns, m in 1:MD, d in 1:5]), sn=up(tr(T.(sn))), ws=up(tr(ws)), wsw=up(tr(T.(wsw))), wi=up(Int32[a[1] for a in W]), wk=up(Int32[a[2] for a in W]), wth=up(tr(T.(wth))), cp=up(tr(cp)), cs=up(Int32[(a - 1) ÷ MD + 1 for a in cs]), cm=up(Int32[(a - 1) % MD + 1 for a in cs]), cj=up(cj), cw=up(T.(cw)), cr=up(tr(m3(cr))), wd=up(T[max(dist[a...], thin) for a in W]), wx=up(T[(near[a...] == 0 ? top : 0.) + slim*max(0., 1 - 2P[a...]) for a in W]), wnr=up(Int32[near[a...] for a in W]), wg=up(tr(wg)), wr=up(permutedims(T.(wr), (3, 1, 2))), lw=up(permutedims(T.(lsw), (3, 1, 2))))
    fl = up(flag); fa = zer(N*Q); ua = zer(4N); init!(backend)(fa, ua, up(v2), up(v0), fl, up(noise), length(noise), p, N; ndrange=(nx, ny, nz)); fb = copy(fa); ub = copy(ua); kk = (bulk!(backend), grad!(backend), facet!(backend), wall!(backend), ends!(backend), tally!(backend), tallyw!(backend))
    State{T}(p, N, fa, fb, ua, ub, fl, up(near), wut, zer(2, ns*ny), zer(ns*ny, MD), zer(ns*ny, 15), zer(nw*ny, 12), tab, up(so), up(d0), up(um === nothing ? zeros(T, nz) : T.(um)), zer(ny, nup, 3), nup, zer(nx, nz, 8), zer(ns), 0, P, dist, C, backend, 0, kk, T(sample), collect(float.(zl)), collect(float.(zu)), ends, zer(ns), up(vm === nothing ? zeros(T, nz) : T.(vm)), up(pt === nothing ? zeros(T, nz) : T.(pt)), open && ends, up(v0[1, :]))
end
function step!(s::State, n=1; before=nothing, wait=true)
    t = s.tab; p = s.p; N = s.N; ny = Int(p.ny); nw = Int(p.nw); ns = Int(p.ns); kb, kg, kf, kw, ke, _, _ = s.k
    for _ in 1:n
        (p.sw > 0 || p.sp > 0) && kg(s.gw, s.ua, t.wi, t.wk, t.lw, p, Int32(N); ndrange=(nw, ny))
        kf(s.gs, s.wut, s.wm, s.sg, s.gw, s.fa, s.ua, t.fp, t.fi, t.fj, t.fg, t.fw, t.fr, t.fv, t.fo, t.fc, t.fcn, t.sn, t.ws, t.wsw, s.ex, p, s.sample, Int32(N); ndrange=(ns, ny))
        kb(s.fb, s.ub, s.fa, s.ua, s.flag, s.near, s.wut, s.so, s.pt, p, Int32(N); ndrange=N)
        kw(s.fb, s.ub, s.fa, s.ua, s.gs, s.wut, t.wi, t.wk, t.wth, t.cp, t.cs, t.cm, t.cj, t.cw, t.cr, t.wd, t.wx, t.wnr, s.gw, s.sg, t.wg, t.wr, s.so, s.pt, p, Int32(N); ndrange=(nw, ny))
        if s.ends; before === nothing || before(s); ke(s.fb, s.ub, s.dm, s.um, s.vm, s.up, s.flag, s.pt, s.dn, s.own, s.nup, p, N; ndrange=(ny, Int(p.nz))); end
        s.fa, s.fb = s.fb, s.fa; s.ua, s.ub = s.ub, s.ua; s.step += 1
    end; wait && KernelAbstractions.synchronize(s.be); s
end
sample!(s::State) = (s.k[6](s.st, s.ua, s.flag, s.p, s.N; ndrange=(Int(s.p.nx), Int(s.p.nz))); s.k[7](s.sf, s.wm, s.p; ndrange=Int(s.p.ns)); s.nst += 1; s)
clear!(s::State) = (fill!(s.st, 0); fill!(s.sf, 0); s.nst = 0; s)
vols(s::State) = (V = zeros(s.N); nx = Int(s.p.nx); ny = Int(s.p.ny); nz = Int(s.p.nz); for k in 1:nz, j in 1:ny, i in 1:nx; V[i + nx*(j - 1 + ny*(k - 1))] = s.vol[i, k]; end; V)
mass(s::State) = (f = Array(s.fa); V = vols(s); sum(V[c]*(1 + sum(Float64(f[c+q*s.N]) for q in 0:Q-1)) for c in 1:s.N if V[c] > 0))
momentum(s::State) = (f = Array(s.fa); V = vols(s); ntuple(d -> sum(V[c]*sum(Float64(f[c+(q-1)*s.N])*(CX, CY, CZ)[d][q] for q in 1:Q) for c in 1:s.N if V[c] > 0), 3))
end
