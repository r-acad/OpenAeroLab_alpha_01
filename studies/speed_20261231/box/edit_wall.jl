# edit_wall.jl: code_v13 -> code_v14: the wall's kernels with tables that begin with the cell or facet (neighbouring work items then read neighbouring numbers), one pass over a facet's entries instead of sixteen, directions' numbers from tables, 32-bit places. Same arithmetic in the same order.
s = read("code_v13/hbox.jl", String)
cutout(a, b) = (i = findfirst(a, s)[1]; j = findnext(b, s, i)[1]; (i, j))
function sub!(a, b, new); i, j = cutout(a, b); global s = s[1:prevind(s, i)]*new*s[j:end]; end
one!(o, n; k=1) = (c = count(o, s); c == k || error("$c times: $o"); global s = replace(s, o => n))
one!("@inline gdr(gw, w, x, y, z) = @inbounds (gw[1, w]*x + gw[5, w]*y + gw[9, w]*z, gw[2, w]*x + gw[6, w]*y + gw[10, w]*z, gw[3, w]*x + gw[7, w]*y + gw[11, w]*z)", "@inline gdr(gw, w, x, y, z) = @inbounds (gw[w, 1]*x + gw[w, 5]*y + gw[w, 9]*z, gw[w, 2]*x + gw[w, 6]*y + gw[w, 10]*z, gw[w, 3]*x + gw[w, 7]*y + gw[w, 11]*z)")
one!("@inline gdp(gw, w, x, y, z) = @inbounds gw[4, w]*x + gw[8, w]*y + gw[12, w]*z", "@inline gdp(gw, w, x, y, z) = @inbounds gw[w, 4]*x + gw[w, 8]*y + gw[w, 12]*z")
one!("@inline row(ik, dj, j, nx, ny) = ", """# the corrections of a particle's number for a change of speed (d) and density (dr), from the direction's own numbers instead of its place in a table
@inline dfc(cx::T, cy::T, cz::T, wt::T, is::T, u, d) where T = T(3)*wt*((cx*d[1] + cy*d[2] + cz*d[3])*(one(T) + T(3)*(cx*u[1] + cy*u[2] + cz*u[3])) - (u[1]*d[1] + u[2]*d[2] + u[3]*d[3])) + (ISO ? is*((one(T) - cx*cx)*u[1]*d[1] + (one(T) - cy*cy)*u[2]*d[2] + (one(T) - cz*cz)*u[3]*d[3]) : zero(T))
@inline iso(q) = CX[q]^2 + CY[q]^2 + CZ[q]^2 == 2 ? 1/12 : -1/6
@inline dfcp(cx::T, cy::T, cz::T, wt::T, u, dr) where T = wt*dr*(one(T) + T(3)*(cx*u[1] + cy*u[2] + cz*u[3]))
@inline wrap32(r::Int32, n::Int32) = r < one(Int32) ? r + n : r > n ? r - n : r
@inline row(ik, dj, j, nx, ny) = """)
one!("dfq, P3; using .VBox.LBMBox:", "dfq, P3; using .VBox.LBMBox: ISO,")
one!("@inline quot(a::Int32, b::Int32)", "@inline onto(q, x, y, z) = (@inbounds (CX[q] == 1 ? x[1] : CX[q] == -1 ? x[2] : zero(Int32)) + (CY[q] == 1 ? y[1] : CY[q] == -1 ? y[2] : zero(Int32)) + (CZ[q] == 1 ? z[1] : CZ[q] == -1 ? z[2] : zero(Int32)))\n@inline quot(a::Int32, b::Int32)")
sub!("@kernel function grad!(", "# one facet:", raw"""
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
""")
sub!("@kernel function facet!(", "# one cell cut by a wall", raw"""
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
""")
sub!("@kernel function wall!(", "# inflow (first column)", raw"""
@kernel function wall!(fb, ub, @Const(fa), @Const(ua), @Const(gs), @Const(wut), @Const(wi), @Const(wk), @Const(wth), @Const(cp), @Const(cs), @Const(cm), @Const(cj), @Const(cw), @Const(cr), @Const(wd), @Const(wx), @Const(wnr), @Const(gw), @Const(sg), @Const(wg), @Const(wr), @Const(so), p::Par{T}, N::Int32) where T
    w64, j64 = @index(Global, NTuple)
    @inbounds begin
        w = w64 % Int32; j = j64 % Int32; o1 = one(Int32); nx, ny, nz, ns, nw = p.nx, p.ny, p.nz, p.ns, p.nw; i = wi[w]; k = wk[w]; c = i + nx*(j - o1 + ny*(k - o1)); N2 = N + N; N3 = N2 + N; ox = offs(i, nx, o1); oy = offs(j, ny, nx); oz = offs(k, nz, nx*ny); e = cp[w, 1]
        Base.Cartesian.@nexprs 19 q -> begin; t = wth[w, q]; a = zero(T); cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); wt = T(WT[q]); is = T(iso(q))
            if t > zero(T); o = c + from(q, ox, oy, oz); a = fa[o + N*(q - 1)%Int32]; G = wg[w, q]; if G > zero(Int32); G += nw*(wrap32(j - CY[q]%Int32, ny) - o1); u = (ua[o], ua[o+N], ua[o+N2]); x = wr[w, 1, q]; y = wr[w, 2, q]; z = wr[w, 3, q]; a += dfc(cx, cy, cz, wt, is, u, gdr(gw, G, x, y, z)) + dfcp(cx, cy, cz, wt, u, gdp(gw, G, x, y, z)); end; a *= t; end
            e2 = cp[w, q+1]; while e < e2; S = cs[e] + ns*(wrap32(j + cj[e], ny) - o1); u = (sg[S, 13], sg[S, 14], sg[S, 15]); x = cr[e, 1]; y = cr[e, 2]; z = cr[e, 3]; a += cw[e]*(gs[S, cm[e]] + dfc(cx, cy, cz, wt, is, u, gdr(sg, S, x, y, z)) + dfcp(cx, cy, cz, wt, u, gdp(sg, S, x, y, z))); e += o1; end; f_q = a; end
        f = Base.Cartesian.@ntuple 19 f
        d = wd[w]; nr = wnr[w]; ut = nr > zero(Int32) ? wut[nr + ns*(j - o1)] : zero(T); l = p.hm > zero(T) ? T(0.4)*d*exp(-T(2)*(d/p.hm)^2)*ut : zero(T); l += wx[w]; tau = T(3)*(p.nu + so[2, i] + l) + T(0.5); a0 = ntuple(_ -> zero(T), Val(6))
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, one(T), a0, (p.Fx, p.Fy, p.Fz)); s = so[1, i]*dv; uc = (ux, uy, uz)
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)%Int32] = out[q] - dfp(q, uc, s, T)
        ub[c] = ux; ub[c+N] = uy; ub[c+N2] = uz; ub[c+N3] = dv - s
    end
end
""")
# the tables, turned
one!("fcn=up(T.(fcn)), sn=up(T.(sn)), ws=up(ws), wsw=up(T.(wsw))", "fcn=up(tr(T.(fcn))), fo=up(Int32[fq[m, s] > 0 ? N*(OPP[fq[m, s]] - 1) : 0 for s in 1:ns, m in 1:MD]), fc=up(T[(q = fq[m, s]; q == 0 ? 0 : (CX[q], CY[q], CZ[q], WT[q], iso(q))[d]) for s in 1:ns, m in 1:MD, d in 1:5]), sn=up(tr(T.(sn))), ws=up(tr(ws)), wsw=up(tr(T.(wsw)))")
one!("tab = (fp=up(fp)", "tr(x) = permutedims(x); N*Q < 2^31 || error(\"too many cells for 32-bit places\"); all(all(diff(findall(>(0), fq[:, s])) .== 1) && fq[1, s] > 0 for s in 1:ns if any(>(0), fq[:, s])) || error(\"gaps among a facet's directions\")\n    tab = (fp=up(tr(fp))")
one!("fr=up(m3(fr))", "fr=up(tr(m3(fr)))"); one!("cr=up(m3(cr))", "cr=up(tr(m3(cr)))"); one!("wth=up(T.(wth)), cp=up(cp), cs=up(cs)", "wth=up(tr(T.(wth))), cp=up(tr(cp)), cs=up(Int32[(a - 1) ÷ MD + 1 for a in cs]), cm=up(Int32[(a - 1) % MD + 1 for a in cs])")
one!("wg=up(wg), wr=up(T.(wr)), lw=up(T.(lsw))", "wg=up(tr(wg)), wr=up(permutedims(T.(wr), (3, 1, 2))), lw=up(permutedims(T.(lsw), (3, 1, 2)))")
one!("zer(MD, ns*ny), zer(15, ns*ny), zer(12, nw*ny)", "zer(ns*ny, MD), zer(ns*ny, 15), zer(nw*ny, 12)")
one!("t.wi, t.wk, t.lw, p, N;", "t.wi, t.wk, t.lw, p, Int32(N);"); one!("t.fv, t.fq, t.fcn, t.sn, t.ws, t.wsw, s.ex, p, s.sample, N;", "t.fv, t.fo, t.fc, t.fcn, t.sn, t.ws, t.wsw, s.ex, p, s.sample, Int32(N);")
one!("t.cp, t.cs, t.cj, t.cw", "t.cp, t.cs, t.cm, t.cj, t.cw"); one!("t.wg, t.wr, s.so, p, N;", "t.wg, t.wr, s.so, p, Int32(N);")
write("code_v14/hbox.jl", s)
l = read("code_v13/law.jl", String); o = "c = Array(s.tab.ws)[:, 1:nx]; w = Float64.(Array(s.tab.wsw)[:, 1:nx]); sn = Float64.(Array(s.tab.sn)[:, 1:nx])"; count(o, l) == 1 || error("law"); write("code_v14/law.jl", replace(l, o => "c = permutedims(Array(s.tab.ws))[:, 1:nx]; w = Float64.(permutedims(Array(s.tab.wsw))[:, 1:nx]); sn = Float64.(permutedims(Array(s.tab.sn))[:, 1:nx])"))
println("written")
