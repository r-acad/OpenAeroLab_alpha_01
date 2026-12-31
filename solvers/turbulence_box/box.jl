# box.jl: a lattice-Boltzmann solver for one box of equal cells, for the processor or the graphics card (KernelAbstractions). See README.md.
# D3Q19, populations shifted by their rest weight; the lattice, moments, rebuilt populations and subgrid models are those of src/octree_q19 (lattice.jl, kernel.jl, collision.jl), checked against them by test_box.jl.
# Periodic in x (with a shift of `sh` cells in z, for walls tilted against the lattice), y and z; solid cells are marked by a signed distance to the wall (positive in the fluid). Cell centres at (i - 1/2, j - 1/2, k - 1/2).
# One step: fb = collide(pull(fa)); the bulk kernel does the cells whose 18 neighbours are fluid, the wall kernel the listed wall cells, with everything the wall needs in one place.
module LBMBox
using KernelAbstractions, Printf
using LinearAlgebra: pinv
const Q = 19
const CX = (0, 1, -1, 0, 0, 0, 0, 1, -1, 1, -1, 1, -1, 1, -1, 0, 0, 0, 0)
const CY = (0, 0, 0, 1, -1, 0, 0, 1, -1, -1, 1, 0, 0, 0, 0, 1, -1, 1, -1)
const CZ = (0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 1, -1, -1, 1, 1, -1, -1, 1)
const WT = (1/3, 1/18, 1/18, 1/18, 1/18, 1/18, 1/18, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36, 1/36)
const OPP = (1, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14, 17, 16, 19, 18)

@inline function moments(f::NTuple{Q,V}) where V
    @inbounds begin
        sx = f[2] + f[3]; dx = f[2] - f[3]; sy = f[4] + f[5]; dy = f[4] - f[5]; sz = f[6] + f[7]; dz = f[6] - f[7]
        sxy = f[8] + f[9]; dxy = f[8] - f[9]; sxY = f[10] + f[11]; dxY = f[10] - f[11]
        sxz = f[12] + f[13]; dxz = f[12] - f[13]; sxZ = f[14] + f[15]; dxZ = f[14] - f[15]
        syz = f[16] + f[17]; dyz = f[16] - f[17]; syZ = f[18] + f[19]; dyZ = f[18] - f[19]
        exy = sxy + sxY; exz = sxz + sxZ; eyz = syz + syZ
        drho = (f[1] + ((sx + sy) + sz)) + ((exy + exz) + eyz)
        mx = dx + ((dxy + dxY) + (dxz + dxZ)); my = dy + ((dxy - dxY) + (dyz + dyZ)); mz = dz + ((dxz - dxZ) + (dyz - dyZ))
        P = (sx + (exy + exz), sy + (exy + eyz), sz + (exz + eyz), sxy - sxY, sxz - sxZ, syz - syZ)
    end
    drho, mx, my, mz, P
end
@inline function pineq(drho::V, rho::V, ux::V, uy::V, uz::V, P::NTuple{6,V}) where V
    d3 = drho*V(1/3); rx = rho*ux; ry = rho*uy; rz = rho*uz
    (P[1] - d3 - rx*ux, P[2] - d3 - ry*uy, P[3] - d3 - rz*uz, P[4] - rx*uy, P[5] - rx*uz, P[6] - ry*uz)
end
# Nineteen directions carry <cx^2 cy^2> of a stream along z wrongly, by -rho uz^2/6 (likewise the two others), so eddies feel how the stream lies on the grid (Bauer, Silva and Ruede, J. Comput. Phys. 405, 109111, 2020). ISO adds the missing part to the equilibrium and leaves all moments up to the third as they are; BOX_ISO=0: without.
const ISO = get(ENV, "BOX_ISO", "1") == "1"
@inline function populations(drho::E, rho::E, ux::E, uy::E, uz::E, a2::NTuple{6,E}, keep::E) where E
    pxx, pyy, pzz, pxy, pxz, pyz = a2
    A = drho - E(1.5)*rho*(ux*ux + uy*uy + uz*uz)
    k2 = E(4.5)*keep; k3 = E(13.5)*keep; r3 = E(3)*rho; r45 = E(4.5)*rho
    t = (pxx + pyy + pzz)*E(1/3); two = E(2); t3 = E(1/3); t23 = E(2/3)
    axxy = two*ux*pxy + uy*pxx; axxz = two*ux*pxz + uz*pxx
    ayyx = two*uy*pxy + ux*pyy; ayyz = two*uy*pyz + uz*pyy
    azzx = two*uz*pxz + ux*pzz; azzy = two*uz*pyz + uy*pzz
    w1 = E(1/18); w2 = E(1/36)
    @inline pair(w, cu, h2, h3) = (e = A + r45*cu*cu + k2*h2; o = r3*cu + k3*h3; (w*(e + o), w*(e - o)))
    f1 = E(1/3)*(A - k2*t)
    f2, f3 = pair(w1, ux, pxx - t, -(ayyx + azzx)*t3); f4, f5 = pair(w1, uy, pyy - t, -(axxy + azzy)*t3); f6, f7 = pair(w1, uz, pzz - t, -(axxz + ayyz)*t3)
    hxy = pxx + pyy - t; hxz = pxx + pzz - t; hyz = pyy + pzz - t
    f8, f9 = pair(w2, ux + uy, hxy + two*pxy, t23*(axxy + ayyx) - t3*(azzx + azzy))
    f10, f11 = pair(w2, ux - uy, hxy - two*pxy, t23*(ayyx - axxy) - t3*(azzx - azzy))
    f12, f13 = pair(w2, ux + uz, hxz + two*pxz, t23*(axxz + azzx) - t3*(ayyx + ayyz))
    f14, f15 = pair(w2, ux - uz, hxz - two*pxz, t23*(azzx - axxz) - t3*(ayyx - ayyz))
    f16, f17 = pair(w2, uy + uz, hyz + two*pyz, t23*(ayyz + azzy) - t3*(axxy + axxz))
    f18, f19 = pair(w2, uy - uz, hyz - two*pyz, t23*(azzy - ayyz) - t3*(axxy - axxz))
    if ISO; r = rho*E(1/24); x = r*ux*ux; y = r*uy*uy; z = r*uz*uz; f1 += E(4)*(x + y + z); X = two*(y + z); Y = two*(x + z); Z = two*(x + y); f2 -= X; f3 -= X; f4 -= Y; f5 -= Y; f6 -= Z; f7 -= Z; f8 += z; f9 += z; f10 += z; f11 += z; f12 += y; f13 += y; f14 += y; f15 += y; f16 += x; f17 += x; f18 += x; f19 += x; end
    (f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, f19)
end
# collision with a body force (Guo) and the second moments blended with `pfd` (sigma = 1: measured moments only)
@inline function collide(f::NTuple{Q,E}, omega::E, sigma::E, pfd::NTuple{6,E}, F::NTuple{3,E}) where E
    drho, mx, my, mz, P = moments(f); rho = drho + one(E); inv = one(E)/rho; h = E(0.5)
    ux = (mx + h*F[1])*inv; uy = (my + h*F[2])*inv; uz = (mz + h*F[3])*inv
    p = pineq(drho, rho, ux, uy, uz, P); s1 = one(E) - sigma
    a2 = (sigma*p[1] + s1*pfd[1], sigma*p[2] + s1*pfd[2], sigma*p[3] + s1*pfd[3], sigma*p[4] + s1*pfd[4], sigma*p[5] + s1*pfd[5], sigma*p[6] + s1*pfd[6])
    b = populations(drho, rho, ux, uy, uz, a2, one(E) - omega); pre = one(E) - h*omega; uF = ux*F[1] + uy*F[2] + uz*F[3]
    out = ntuple(Val(Q)) do i
        cx = E(CX[i]); cy = E(CY[i]); cz = E(CZ[i]); cu = cx*ux + cy*uy + cz*uz; cF = cx*F[1] + cy*F[2] + cz*F[3]
        @inbounds b[i] + E(WT[i])*(E(1.5)*cF + pre*(E(9)*cu*cF - E(3)*uF)); end
    out, drho, rho, ux, uy, uz
end
@inline function nu_wale(g::NTuple{9,T}, cw::T) where T
    g11, g12, g13, g21, g22, g23, g31, g32, g33 = g
    s12 = T(0.5)*(g12 + g21); s13 = T(0.5)*(g13 + g31); s23 = T(0.5)*(g23 + g32)
    q11 = g11*g11 + g12*g21 + g13*g31; q12 = g11*g12 + g12*g22 + g13*g32; q13 = g11*g13 + g12*g23 + g13*g33
    q21 = g21*g11 + g22*g21 + g23*g31; q22 = g21*g12 + g22*g22 + g23*g32; q23 = g21*g13 + g22*g23 + g23*g33
    q31 = g31*g11 + g32*g21 + g33*g31; q32 = g31*g12 + g32*g22 + g33*g32; q33 = g31*g13 + g32*g23 + g33*g33
    tr = (q11 + q22 + q33)/T(3); d11 = q11 - tr; d22 = q22 - tr; d33 = q33 - tr
    d12 = T(0.5)*(q12 + q21); d13 = T(0.5)*(q13 + q31); d23 = T(0.5)*(q23 + q32)
    ss = g11*g11 + g22*g22 + g33*g33 + T(2)*(s12*s12 + s13*s13 + s23*s23); dd = d11*d11 + d22*d22 + d33*d33 + T(2)*(d12*d12 + d13*d13 + d23*d23)
    cw*cw*dd*sqrt(dd)/(ss*ss*sqrt(ss) + dd*sqrt(sqrt(dd)) + T(1e-20))
end
@inline function nu_vreman(g::NTuple{9,T}, c::T) where T
    g11, g12, g13, g21, g22, g23, g31, g32, g33 = g
    b11 = g11*g11 + g21*g21 + g31*g31; b22 = g12*g12 + g22*g22 + g32*g32; b33 = g13*g13 + g23*g23 + g33*g33
    b12 = g11*g12 + g21*g22 + g31*g32; b13 = g11*g13 + g21*g23 + g31*g33; b23 = g12*g13 + g22*g23 + g32*g33
    bb = b11*b22 - b12*b12 + b11*b33 - b13*b13 + b22*b33 - b23*b23; aa = b11 + b22 + b33
    (aa <= T(1e-20)) | (bb <= zero(T)) ? zero(T) : c*sqrt(bb/aa)
end
@inline subgrid(m::Int32, g, c) = m == Int32(1) ? nu_wale(g, c) : m == Int32(2) ? nu_vreman(g, c) : zero(c)
# near the wall the cells cannot hold the eddies that carry the friction, and WALE gives nothing in plain shear: Prandtl's mixing length 0.4 d, faded over the height hm. With the cell's own shear it feeds on itself (weaker eddies, more shear, more mixing, weaker eddies: at 45 degrees the eddies' share of the friction 2.5 cells from the wall fell from 0.20 to 0.09), so the shear is the law's, friction speed over 0.4 d, the friction speed being that of the nearest wall cell (ut > 0); ut = 0: the cell's shear. The distance d travels in the cell's flag: (flag - 2)/32 cells
@inline function near_wall(fl::UInt8, g::NTuple{9,T}, hm::T, ut::T) where T
    fl > 0x02 || return zero(T); d = T(fl - 0x02)/T(32); l = T(0.4)*d*exp(-(d/hm)^2); ut > zero(T) && return l*exp(-(d/hm)^2)*ut
    a = g[2] + g[4]; b = g[3] + g[7]; c = g[6] + g[8]; l*l*sqrt(T(2)*(g[1]*g[1] + g[5]*g[5] + g[9]*g[9]) + a*a + b*b + c*c); end
@inline function pfd_of(g::NTuple{9,T}, rho::T, tau::T) where T
    c = -rho*tau/T(3); (c*T(2)*g[1], c*T(2)*g[5], c*T(2)*g[9], c*(g[2] + g[4]), c*(g[3] + g[7]), c*(g[6] + g[8])); end

# Reichardt's law, its slope, and the friction velocity for speed U at distance y
@inline uplus(yp::T) where T = log1p(T(0.4)*yp)/T(0.4) + T(7.8)*(one(T) - exp(-yp/T(11)) - yp/T(11)*exp(-T(0.33)*yp))
@inline duplus(yp::T) where T = one(T)/(one(T) + T(0.4)*yp) + T(7.8)/T(11)*(exp(-yp/T(11)) - exp(-T(0.33)*yp) + T(0.33)*yp*exp(-T(0.33)*yp))
@inline function utau_of(U::T, y::T, nu::T, ut0::T) where T
    ut = max(ut0, T(1e-6)); for _ in 1:8; ut = T(0.5)*(ut + max(U/max(uplus(y*ut/nu), T(1e-3)), T(1e-7))); end; ut; end

# neighbour index with the wraps: x (shift sh in z), y, z
@inline function at(i, j, k, nx, ny, nz, sh)
    (i < 1) && (i += nx; k += sh); (i > nx) && (i -= nx; k -= sh); (j < 1) && (j += ny); (j > ny) && (j -= ny); (k < 1) && (k += nz); (k > nz) && (k -= nz); i + nx*(j - 1 + ny*(k - 1)); end

struct Par{T}; nx::Int32; ny::Int32; nz::Int32; sh::Int32; nu::T; sigma::T; sgs::Int32; csgs::T; Fx::T; Fy::T; Fz::T; wall::Int32; tf::T; hm::T; sw::T; end      # wall: 0 noslip, 1 slip, 2 force, 3 free (force with no friction, for the plug-flow check), 4 ghost, 5 ghost without friction, 6 law (ghost, with the wall cell's speed set from the law), 7 the same without friction; sw: weight of the measured stress in the wall cells of the ghost wall; tf: weight of the new sample in its running mean; hm: height (cells) over which the near-wall mixing length fades, 0: none

@kernel function bulk!(fb, ub, @Const(fa), @Const(ua), @Const(flag), @Const(near), @Const(wut), p::Par{T}, N) where T
    c = @index(Global, Linear)
    @inbounds if flag[c] == 0x01 || flag[c] > 0x02
        nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1
        f = ntuple(q -> fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)], Val(Q))
        xp = at(i+1, j, k, nx, ny, nz, sh); xm = at(i-1, j, k, nx, ny, nz, sh); yp = at(i, j+1, k, nx, ny, nz, sh); ym = at(i, j-1, k, nx, ny, nz, sh); zp = at(i, j, k+1, nx, ny, nz, sh); zm = at(i, j, k-1, nx, ny, nz, sh); h = T(0.5)
        g = (h*(ua[xp] - ua[xm]), h*(ua[xp+N] - ua[xm+N]), h*(ua[xp+2N] - ua[xm+2N]), h*(ua[yp] - ua[ym]), h*(ua[yp+N] - ua[ym+N]), h*(ua[yp+2N] - ua[ym+2N]), h*(ua[zp] - ua[zm]), h*(ua[zp+N] - ua[zm+N]), h*(ua[zp+2N] - ua[zm+2N]))
        tau = T(3)*(p.nu + subgrid(p.sgs, g, p.csgs) + near_wall(flag[c], g, p.hm, near[c] > 0 ? wut[near[c]] : zero(T))) + h
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, p.sigma, pfd_of(g, one(T), tau), (p.Fx, p.Fy, p.Fz))
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz; ub[c+3N] = dv
    end
end

# one wall cell. wc: cell; wq[q, w]: distance to the wall along direction q in links (0: no wall on that link); wn: normal (3), distance of the cell, area; ws, wsw: eight cells and weights of the sampling point; wys: its distance
# us: running mean of the sampled speed (3); wut: friction velocity; wm: friction taken (3), for the balance
@kernel function wall!(fb, ub, us, wut, wm, @Const(fa), @Const(ua), @Const(flag), @Const(wc), @Const(wq), @Const(wn), @Const(ws), @Const(wsw), @Const(wys), p::Par{T}, N) where T
    w = @index(Global, Linear)
    @inbounds begin
        c = Int(wc[w]); nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1; h = T(0.5)
        n1, n2, n3, yc, area = wn[1, w], wn[2, w], wn[3, w], wn[4, w], wn[5, w]
        # populations: pulled, or returned by a wall at rest (Bouzidi's linear rule; at q = 1/2 the plain half-way rule, which keeps mass)
        fr = ntuple(Val(Q)) do q
            o = OPP[q]; d = wq[o, w]
            if d == zero(T); fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)]
            else; a = fa[c + N*(o - 1)]
                if d < h; b = at(i + CX[q], j + CY[q], k + CZ[q], nx, ny, nz, sh); fluid = flag[b] != 0x00; fluid ? T(2)*d*a + (one(T) - T(2)*d)*fa[b + N*(o - 1)] : a
                else; a/(T(2)*d) + (one(T) - one(T)/(T(2)*d))*fa[c + N*(q - 1)]; end; end; end
        # mass sent into the wall and mass returned, and the momentum the links take
        ms = ntuple(q -> wq[q, w] == zero(T) ? zero(T) : fa[c + N*(q - 1)], Val(Q)); mr = ntuple(q -> wq[q, w] == zero(T) ? zero(T) : fr[OPP[q]], Val(Q))
        dm = sum(ms) - sum(mr); Mx = zero(T); My = zero(T); Mz = zero(T); Base.Cartesian.@nexprs 19 q -> (s = ms[q] + mr[q]; Mx += T(CX[q])*s; My += T(CY[q])*s; Mz += T(CZ[q])*s)
        fm = ntuple(q -> q == 1 ? fr[1] + dm : fr[q], Val(Q)); fw = fm                      # the difference goes to the rest population: no mass is made or lost at the wall
        Mn = Mx*n1 + My*n2 + Mz*n3; M1 = Mx - Mn*n1; M2 = My - Mn*n2; M3 = Mz - Mn*n3        # along the wall
        # the law's friction from the sampled speed
        v1 = zero(T); v2 = zero(T); v3 = zero(T); Base.Cartesian.@nexprs 8 m -> (s = Int(ws[m, w]); z = wsw[m, w]; v1 += z*ua[s]; v2 += z*ua[s+N]; v3 += z*ua[s+2N])
        v1 = us[1, w] + p.tf*(v1 - us[1, w]); v2 = us[2, w] + p.tf*(v2 - us[2, w]); v3 = us[3, w] + p.tf*(v3 - us[3, w]); us[1, w] = v1; us[2, w] = v2; us[3, w] = v3
        vn = v1*n1 + v2*n2 + v3*n3; t1 = v1 - vn*n1; t2 = v2 - vn*n2; t3 = v3 - vn*n3; U = sqrt(t1*t1 + t2*t2 + t3*t3) + T(1e-12); t1 /= U; t2 /= U; t3 /= U
        ut = utau_of(U, wys[w], p.nu, wut[w]); wut[w] = ut; tw = p.wall == Int32(3) ? zero(T) : ut*ut*area
        # gradient of the velocity in the cell: differences between fluid neighbours, the slope across the wall from the law
        dif(a, b) = (fa_ = flag[a] != 0x00; fb_ = flag[b] != 0x00; hh = fa_ && fb_ ? h : one(T); A = fa_ ? a : c; B = fb_ ? b : c; (hh*(ua[A] - ua[B]), hh*(ua[A+N] - ua[B+N]), hh*(ua[A+2N] - ua[B+2N])))
        gx = dif(at(i+1, j, k, nx, ny, nz, sh), at(i-1, j, k, nx, ny, nz, sh)); gy = dif(at(i, j+1, k, nx, ny, nz, sh), at(i, j-1, k, nx, ny, nz, sh)); gz = dif(at(i, j, k+1, nx, ny, nz, sh), at(i, j, k-1, nx, ny, nz, sh))
        F1, F2, F3 = p.Fx, p.Fy, p.Fz; sg = p.sigma
        if p.wall == Int32(0)
            wm[1, w] = M1; wm[2, w] = M2; wm[3, w] = M3; g = (gx..., gy..., gz...); tau = T(3)*(p.nu + subgrid(p.sgs, g, p.csgs)) + h
        else
            a1 = n1*gx[1] + n2*gy[1] + n3*gz[1]; a2 = n1*gx[2] + n2*gy[2] + n3*gz[2]; a3 = n1*gx[3] + n2*gy[3] + n3*gz[3]; an = a1*n1 + a2*n2 + a3*n3; y1 = yc*ut/p.nu; y2 = y1 + ut/p.nu; s = ut*max(T(2)*(uplus(y2) - uplus(y1)) - ut/p.nu*duplus(y2), T(0.1)*ut/p.nu*duplus(y1))
            b1 = s*t1 + an*n1 - a1; b2 = s*t2 + an*n2 - a2; b3 = s*t3 + an*n3 - a3                                                          # what the slope across the wall lacks; s is not the law's slope at the point (far too steep near the wall) but the one with which the lattice makes the speed difference to the next cell out, (s + next slope)/2, equal to the law's
            g = (gx[1] + n1*b1, gx[2] + n1*b2, gx[3] + n1*b3, gy[1] + n2*b1, gy[2] + n2*b2, gy[3] + n2*b3, gz[1] + n3*b1, gz[2] + n3*b2, gz[3] + n3*b3)
            tau = T(3)*max(p.nu, ut*ut/max(s, T(1e-12))) + h                                                                                # the viscosity that carries the law's friction at that slope
            wm[1, w] = tw*t1; wm[2, w] = tw*t2; wm[3, w] = tw*t3
            if p.wall >= Int32(2); F1 += M1 - tw*t1; F2 += M2 - tw*t2; F3 += M3 - tw*t3; sg = zero(T)                                       # exact friction: what the links took beyond it is given back
            else
                # slide the wall along (e1, e2) so that the links take tw along the flow and nothing across: 6 sum w c c . uw = M - tw t
                kxx = kyy = kzz = kxy = kxz = kyz = zero(T); Base.Cartesian.@nexprs 19 q -> (if wq[q, w] != zero(T); z = T(6)*T(WT[q]); kxx += z*T(CX[q]*CX[q]); kyy += z*T(CY[q]*CY[q]); kzz += z*T(CZ[q]*CZ[q]); kxy += z*T(CX[q]*CY[q]); kxz += z*T(CX[q]*CZ[q]); kyz += z*T(CY[q]*CZ[q]); end)
                e1, e2, e3 = n2*t3 - n3*t2, n3*t1 - n1*t3, n1*t2 - n2*t1; Kt = (kxx*t1 + kxy*t2 + kxz*t3, kxy*t1 + kyy*t2 + kyz*t3, kxz*t1 + kyz*t2 + kzz*t3); Ke = (kxx*e1 + kxy*e2 + kxz*e3, kxy*e1 + kyy*e2 + kyz*e3, kxz*e1 + kyz*e2 + kzz*e3)
                A11 = Kt[1]*t1 + Kt[2]*t2 + Kt[3]*t3; A12 = Ke[1]*t1 + Ke[2]*t2 + Ke[3]*t3; A22 = Ke[1]*e1 + Ke[2]*e2 + Ke[3]*e3; r1 = M1*t1 + M2*t2 + M3*t3 - tw; r2 = M1*e1 + M2*e2 + M3*e3; D = A11*A22 - A12*A12
                if D > T(1e-4); x1 = (r1*A22 - r2*A12)/D; x2 = (r2*A11 - r1*A12)/D; w1 = x1*t1 + x2*e1; w2 = x1*t2 + x2*e2; w3 = x1*t3 + x2*e3
                    fs = ntuple(q -> wq[OPP[q], w] == zero(T) ? fm[q] : fm[q] + T(6)*T(WT[q])*(T(CX[q])*w1 + T(CY[q])*w2 + T(CZ[q])*w3), Val(Q)); fsum = zero(T); Base.Cartesian.@nexprs 19 q -> (wq[OPP[q], w] == zero(T) || (fsum += T(6)*T(WT[q])*(T(CX[q])*w1 + T(CY[q])*w2 + T(CZ[q])*w3))); fw = Base.setindex(fs, fs[1] - fsum, 1)
                else; F1 += M1 - tw*t1; F2 += M2 - tw*t2; F3 += M3 - tw*t3; end
            end
        end
        out, _, _, ux, uy, uz = collide(fw, one(T)/tau, sg, pfd_of(g, one(T), tau), (F1, F2, F3))
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz
    end
end

# one population of `populations`, along c = (cx, cy, cz) with weight wt
@inline function popq(cx::E, cy::E, cz::E, wt::E, drho::E, rho::E, ux::E, uy::E, uz::E, a2::NTuple{6,E}, keep::E) where E
    pxx, pyy, pzz, pxy, pxz, pyz = a2; two = E(2); t3 = E(1/3); cu = cx*ux + cy*uy + cz*uz
    h2 = cx*cx*pxx + cy*cy*pyy + cz*cz*pzz + two*(cx*cy*pxy + cx*cz*pxz + cy*cz*pyz) - (pxx + pyy + pzz)*t3
    axxy = two*ux*pxy + uy*pxx; axxz = two*ux*pxz + uz*pxx; ayyx = two*uy*pxy + ux*pyy; ayyz = two*uy*pyz + uz*pyy; azzx = two*uz*pxz + ux*pzz; azzy = two*uz*pyz + uy*pzz
    h3 = cx*((cy*cy - t3)*ayyx + (cz*cz - t3)*azzx) + cy*((cx*cx - t3)*axxy + (cz*cz - t3)*azzy) + cz*((cx*cx - t3)*axxz + (cy*cy - t3)*ayyz)
    wt*(drho - E(1.5)*rho*(ux*ux + uy*uy + uz*uz) + E(4.5)*rho*cu*cu + E(4.5)*keep*h2 + E(3)*rho*cu + E(13.5)*keep*h3)
end

const GO = Tuple(parse.(Float64, split(get(ENV, "GHOST", "1,1,1,0,.5,1e9,.5,0,0,1,0,0,0,0"), ",")))      # trial switches of the ghost wall: limit of the normal speed's change, share of the residual force, share of the mass held, least distance of the cell from the wall for the normal speed, and for the law's slope, limit of the residual force in units of the law's friction, distance whose speed passes the stair's faces, pull of the ghost wall's cells towards the law's speed, pressure of the stair's faces from the sampling point (1) or the cell (0), own stream through each face with the net of a stretch of wall taken back (1), share of the normal speed that passes a face above the wall, momentum of the faces with that same normal speed (1) or the cell's (0), viscosity of the wall cell: the whole friction over the law's slope (0) or the bulk's near-wall rule at the cell's distance (1), what comes from the solid side made from the state one link back along the wall (1) or the cell's own (0); 2: only its pressure
# slopes along the wall of the three speeds and the density at a wall cell, from its fluid neighbours (least squares, weights in wtg; what varies across the wall, straight or curved, is taken out, and so is the law's own logarithm: L1, L2, L3 is the law's friction speed along the stream, its slope at unit speed is in the last three rows of wtg)
@inline function along(ua, wtg, w, c, i, j, k, nx, ny, nz, sh, N, L1, L2, L3)
    T = eltype(wtg); Base.Cartesian.@nexprs 4 a -> (gx_a = zero(T); gy_a = zero(T); gz_a = zero(T))
    @inbounds Base.Cartesian.@nexprs 18 m -> (a1 = wtg[3m-2, w]; a2 = wtg[3m-1, w]; a3 = wtg[3m, w]; if (a1 != zero(T)) | (a2 != zero(T)) | (a3 != zero(T)); o = at(i + CX[m+1], j + CY[m+1], k + CZ[m+1], nx, ny, nz, sh); Base.Cartesian.@nexprs 4 a -> (v = ua[o + (a-1)*N] - ua[c + (a-1)*N]; gx_a += a1*v; gy_a += a2*v; gz_a += a3*v); end)
    @inbounds a1 = wtg[55, w]; @inbounds a2 = wtg[56, w]; @inbounds a3 = wtg[57, w]; gx_1 -= a1*L1; gy_1 -= a2*L1; gz_1 -= a3*L1; gx_2 -= a1*L2; gy_2 -= a2*L2; gz_2 -= a3*L2; gx_3 -= a1*L3; gy_3 -= a2*L3; gz_3 -= a3*L3
    (gx_1, gy_1, gz_1, gx_2, gy_2, gz_2, gx_3, gy_3, gz_3, gx_4, gy_4, gz_4); end
# the change of the state one link back along the wall, (cx, cy, cz) being the direction of travel; the speed's part along the wall only
@inline function back(G::NTuple{12,T}, cx::T, cy::T, cz::T, n1::T, n2::T, n3::T, share::T) where T
    @inbounds d1 = -share*(cx*G[1] + cy*G[2] + cz*G[3]); @inbounds d2 = -share*(cx*G[4] + cy*G[5] + cz*G[6]); @inbounds d3 = -share*(cx*G[7] + cy*G[8] + cz*G[9]); @inbounds d4 = -share*(cx*G[10] + cy*G[11] + cz*G[12]); dn = d1*n1 + d2*n2 + d3*n3
    GO[14] == 2 ? (zero(T), zero(T), zero(T), d4) : (d1 - dn*n1, d2 - dn*n2, d3 - dn*n3, d4); end
# one wall cell, the wall as fluid that goes on (wall = 4; 5: without friction): what arrives from the solid side is made as in a fluid of the cell's density, its speed carried on with the law's slope, and the law's friction as its stress.
# A uniform stream along the wall is kept exactly at any angle (plug.jl). wn[5]: the links' area along the normal; wl: mass that a stream along the wall carries through the stair's faces (sums to nearly nothing, the rest given back over all wall cells in the next step: leak); any other mass lost through the links returns to the cell at once, otherwise the walls at 14 and 27 degrees grow unstable from rounding; wm: friction taken.
@kernel function ghost!(fb, ub, us, wut, wm, wl, wb, @Const(wa), @Const(wk), @Const(wkw), @Const(wtg), @Const(fa), @Const(ua), @Const(flag), @Const(wc), @Const(wq), @Const(wn), @Const(ws), @Const(wsw), @Const(wys), leak::T, p::Par{T}, N) where T
    w = @index(Global, Linear)
    @inbounds begin
        c = Int(wc[w]); nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1; h = T(0.5); free = p.wall == Int32(5) || p.wall == Int32(7)
        n1, n2, n3, yc, area = wn[1, w], wn[2, w], wn[3, w], wn[4, w], wn[5, w]
        fo = ntuple(q -> fa[c + N*(q - 1)], Val(Q)); dr, mx, my, mz, _ = moments(fo); rho = dr + one(T); u1 = mx/rho; u2 = my/rho; u3 = mz/rho
        smp(d) = (v = zero(T); Base.Cartesian.@nexprs 8 m -> (v += wsw[m, w]*ua[Int(ws[m, w]) + d*N]); v)
        v1 = us[1, w] + p.tf*(smp(0) - us[1, w]); v2 = us[2, w] + p.tf*(smp(1) - us[2, w]); v3 = us[3, w] + p.tf*(smp(2) - us[3, w]); us[1, w] = v1; us[2, w] = v2; us[3, w] = v3
        vn = v1*n1 + v2*n2 + v3*n3; w1 = v1 - vn*n1; w2 = v2 - vn*n2; w3 = v3 - vn*n3; U = sqrt(w1*w1 + w2*w2 + w3*w3) + T(1e-12); t1 = w1/U; t2 = w2/U; t3 = w3/U
        ut = utau_of(U, wys[w], p.nu, wut[w]); wut[w] = ut; y1 = max(yc, T(GO[5]))*ut/p.nu; y2 = y1 + ut/p.nu; sl = ut*max(T(2)*(uplus(y2) - uplus(y1)) - ut/p.nu*duplus(y2), T(0.1)*ut/p.nu*duplus(y1)); s = free ? zero(T) : sl; lw = T(0.4)*yc*exp(-(yc/p.hm)^2); nut = free ? p.nu : T(GO[13]) > zero(T) ? max(p.nu, lw*lw*sl) : max(p.nu, ut*ut/max(sl, T(1e-12))); tw = free ? zero(T) : ut*ut; lim = T(GO[6])*ut*ut; ur = free ? U : ut*uplus(T(GO[7])*ut/p.nu); qs1 = ur*t1; qs2 = ur*t2; qs3 = ur*t3      # q: the stream that passes the stair's faces: one speed along the wall, so that the faces cancel (each cell's own speed blows on the wall the stream climbs and sucks on the other)
        tau = T(3)*nut + h; om = one(T)/tau; un = u1*n1 + u2*n2 + u3*n3
        z = -rho*tau/T(3)*s; a2 = (z*T(2)*t1*n1, z*T(2)*t2*n2, z*T(2)*t3*n3, z*(t1*n2 + t2*n1), z*(t1*n3 + t3*n1), z*(t2*n3 + t3*n2)); a0 = ntuple(_ -> zero(T), Val(6))
        sb = T(min(GO[14], 1)); G = sb > zero(T) ? along(ua, wtg, w, c, i, j, k, nx, ny, nz, sh, N, free ? zero(T) : ut*t1, free ? zero(T) : ut*t2, free ? zero(T) : ut*t3) : ntuple(_ -> zero(T), Val(12))
        fr = ntuple(Val(Q)) do q
            o = OPP[q]
            if wq[o, w] == zero(T); fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)]
            else; cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); cn = cx*n1 + cy*n2 + cz*n3; dn = un*max(-cn/max(yc, T(GO[4])), -T(GO[1])); bk = back(G, cx, cy, cz, n1, n2, n3, sb); popq(cx, cy, cz, T(WT[q]), dr + bk[4], rho + bk[4], u1 + dn*n1 - s*cn*t1 + bk[1], u2 + dn*n2 - s*cn*t2 + bk[2], u3 + dn*n3 - s*cn*t3 + bk[3], a2, one(T) - om); end; end
        thb = zero(T)                                                                       # mass that comes in beyond the cell's own stream because the state one link back along the wall differs
        own = T(GO[10]) > zero(T)                                                           # each face passes the cell's own stream and pressure, and what a short stretch of wall passes in all is taken back there
        e1 = zero(T); e2 = zero(T); e3 = zero(T); e4 = zero(T); m1 = zero(T); m2 = zero(T); m3 = zero(T); m4 = zero(T)     # e: the stretch's net passage in the last step beyond that of its mean stream m, by area
        if own; Base.Cartesian.@nexprs 24 m -> (z9 = wkw[m, w]*area; if z9 > zero(T); kc = Int(wk[m, w]); e1 += z9*wa[1, kc]; e2 += z9*wa[2, kc]; e3 += z9*wa[3, kc]; e4 += z9*wa[4, kc]; za = wkw[m, w]*wn[5, kc]; m1 += za*wa[5, kc]; m2 += za*wa[6, kc]; m3 += za*wa[7, kc]; m4 += za*wa[8, kc]; end); end
        dsm = zero(T); if !own && T(GO[9]) > zero(T); Base.Cartesian.@nexprs 8 m -> (wz = wsw[m, w]; if wz > zero(T); cs = Int(ws[m, w]); Base.Cartesian.@nexprs 19 q -> (dsm += wz*fa[cs + N*(q - 1)]); end); end
        ds = !own && T(GO[9]) > zero(T) ? dsm : dr; q1 = own ? u1 : qs1; q2 = own ? u2 : qs2; q3 = own ? u3 : qs3; g1 = own ? u1 - un*n1 : qs1; g2 = own ? u2 - un*n2 : qs2; g3 = own ? u3 - un*n3 : qs3                                                  # pressure on the stair's faces: that of the sampling point, one along the wall; each cell's own pushes the stream along the stairs
        L1 = zero(T); L2 = zero(T); L3 = zero(T); thm = zero(T); dm = zero(T); Mx = zero(T); My = zero(T); Mz = zero(T); thr = zero(T)              # through the links: mass, and momentum beyond that of the stream q
        Base.Cartesian.@nexprs 19 q -> (if wq[q, w] != zero(T); ex = T(CX[q]); ey = T(CY[q]); ez = T(CZ[q]); go = fo[q]; gi = fr[OPP[q]]; dm += go - gi; fn = T(GO[11])*un*clamp(one(T) + (ex*n1 + ey*n2 + ez*n3)/(T(2)*yc), zero(T), one(T)); thr += T(6)*T(WT[q])*(ex*(g1 + fn*n1) + ey*(g2 + fn*n2) + ez*(g3 + fn*n3))      # fn: the normal speed at the face, falling linearly to nothing at the wall itself      # names of their own: a name shared with the closure above is boxed and costs 20 times the time
            fm = own ? T(GO[12])*(fn - un) : zero(T); me = popq(ex, ey, ez, T(WT[q]), ds, ds + one(T), q1 + fm*n1, q2 + fm*n2, q3 + fm*n3, a0, zero(T)) + popq(-ex, -ey, -ez, T(WT[q]), ds, ds + one(T), q1 + fm*n1, q2 + fm*n2, q3 + fm*n3, a0, zero(T)); if sb > zero(T); bb = back(G, -ex, -ey, -ez, n1, n2, n3, sb); md = popq(-ex, -ey, -ez, T(WT[q]), ds + bb[4], ds + bb[4] + one(T), q1 + bb[1], q2 + bb[2], q3 + bb[3], a0, zero(T)) - popq(-ex, -ey, -ez, T(WT[q]), ds, ds + one(T), q1, q2, q3, a0, zero(T)); else; md = zero(T); end; thb += md; mo = go + gi - me - md; Mx += ex*mo; My += ey*mo; Mz += ez*mo; mm = me - popq(ex, ey, ez, T(WT[q]), m4, m4 + one(T), m1, m2, m3, a0, zero(T)) - popq(-ex, -ey, -ez, T(WT[q]), m4, m4 + one(T), m1, m2, m3, a0, zero(T)); L1 += ex*mm; L2 += ey*mm; L3 += ez*mm; thm += T(6)*T(WT[q])*(ex*m1 + ey*m2 + ez*m3); end)
        thr *= rho; Ln = L1*n1 + L2*n2 + L3*n3; wb[1, w] = L1 - Ln*n1; wb[2, w] = L2 - Ln*n2; wb[3, w] = L3 - Ln*n3; wb[4, w] = thr - thm*(m4 + one(T)); wb[5, w] = g1; wb[6, w] = g2; wb[7, w] = g3; wb[8, w] = dr
        thr = T(GO[3])*(thr - e4 - thb) + (one(T) - T(GO[3]))*dm; wl[w] = thr; Mn = Mx*n1 + My*n2 + Mz*n3; r1 = Mx - Mn*n1 - tw*area*t1 + e1; r2 = My - Mn*n2 - tw*area*t2 + e2; r3 = Mz - Mn*n3 - tw*area*t3 + e3; wm[1, w] = tw*area*t1; wm[2, w] = tw*area*t2; wm[3, w] = tw*area*t3
        dif(a, b) = (fa_ = flag[a] != 0x00; fb_ = flag[b] != 0x00; hh = fa_ && fb_ ? h : one(T); A = fa_ ? a : c; B = fb_ ? b : c; (hh*(ua[A] - ua[B]), hh*(ua[A+N] - ua[B+N]), hh*(ua[A+2N] - ua[B+2N])))
        gx = dif(at(i+1, j, k, nx, ny, nz, sh), at(i-1, j, k, nx, ny, nz, sh)); gy = dif(at(i, j+1, k, nx, ny, nz, sh), at(i, j-1, k, nx, ny, nz, sh)); gz = dif(at(i, j, k+1, nx, ny, nz, sh), at(i, j, k-1, nx, ny, nz, sh))
        a1 = n1*gx[1] + n2*gy[1] + n3*gz[1]; aa = n1*gx[2] + n2*gy[2] + n3*gz[2]; a3 = n1*gx[3] + n2*gy[3] + n3*gz[3]; an = a1*n1 + aa*n2 + a3*n3; b1 = s*t1 + an*n1 - a1; b2 = s*t2 + an*n2 - aa; b3 = s*t3 + an*n3 - a3
        g = (gx[1] + n1*b1, gx[2] + n1*b2, gx[3] + n1*b3, gy[1] + n2*b1, gy[2] + n2*b2, gy[3] + n2*b3, gz[1] + n3*b1, gz[2] + n3*b2, gz[3] + n3*b3)
        fw = Base.setindex(fr, fr[1] + dm - thr + leak, 1); out, dv, _, ux, uy, uz = collide(fw, om, p.sw, pfd_of(g, one(T), tau), (p.Fx + T(GO[2])*clamp(r1, -lim, lim), p.Fy + T(GO[2])*clamp(r2, -lim, lim), p.Fz + T(GO[2])*clamp(r3, -lim, lim)))
        if T(GO[8]) > zero(T) && p.wall < Int32(6)                                          # a pull of the cell's speed towards the law's at its distance
            Uq = free ? U : ut*uplus(yc*ut/p.nu); vq = vn*min(yc/wys[w], one(T)); dn2, _, _, _, _ = moments(out); z8 = T(GO[8]); px = z8*(Uq*t1 + vq*n1 - ux); py = z8*(Uq*t2 + vq*n2 - uy); pz = z8*(Uq*t3 + vq*n3 - uz)
            ot = out; out = ntuple(q -> ot[q] + T(3)*T(WT[q])*(dn2 + one(T))*(T(CX[q])*px + T(CY[q])*py + T(CZ[q])*pz), Val(Q)); ux += px; uy += py; uz += pz; end
        if p.wall >= Int32(6)                                                              # law: the cell keeps its mass, its speed is the law's at its distance, its stress the law's friction; no momentum is kept in the cell
            dn1, _, _, _, _ = moments(fw); rn = dn1 + one(T); Ul = free ? U : ut*uplus(yc*ut/p.nu); vv = vn*min(yc/wys[w], one(T)); ux = Ul*t1 + vv*n1; uy = Ul*t2 + vv*n2; uz = Ul*t3 + vv*n3; out = populations(dn1, rn, ux, uy, uz, a2, one(T) - om); end
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz; ub[c+3N] = dv
    end
end

# the part of a symmetric tensor that shears across the wall: A n (*) n + n (*) A n - 2 (n A n) n (*) n
@inline function across(a::NTuple{6,T}, n1::T, n2::T, n3::T) where T
    v1 = a[1]*n1 + a[4]*n2 + a[5]*n3; v2 = a[4]*n1 + a[2]*n2 + a[6]*n3; v3 = a[5]*n1 + a[6]*n2 + a[3]*n3; z = T(2)*(v1*n1 + v2*n2 + v3*n3)
    (T(2)*v1*n1 - z*n1*n1, T(2)*v2*n2 - z*n2*n2, T(2)*v3*n3 - z*n3*n3, v1*n2 + v2*n1 - z*n1*n2, v1*n3 + v3*n1 - z*n1*n3, v2*n3 + v3*n2 - z*n2*n3); end
const WP = parse(Float64, get(ENV, "FITW", "0"))
const MI = Tuple(parse.(Float64, split(get(ENV, "MIRROR", "1,1,1,3,1,1,1,1,0,.1,1"), ",")))      # trial switches of the mirror wall: normal speed behind the wall: mirrored and beyond the cell's own distance by continuity (1), mirrored and then constant (0), by continuity alone (2); share of the links' mass beyond the smooth stream's that returns to the cell at once; share of the slopes along the wall; the cell's measured stress, mirrored (1), or the law's alone (0) in what comes from the solid side; share of the law's shear in place of the measured one across the wall in the cell itself
# one wall cell, the flow carried on behind the wall (wall = 8; 9: without friction): what arrives from a solid cell is made from the state there: density and speed along the wall as in the wall cell, moved along the wall with their slopes (gk, gw: a least-squares fit over the fluid cells within 2.3 cells, the variation across the wall and the law's logarithm taken out),
# the speed along the wall carried on with the law's slope, the normal speed mirrored (nothing at the wall). The links' share of the law's friction is replaced by the friction itself; what the links pass besides (the stream through the stair's faces) stays where it is, but for the mean over a stretch of wall, which is taken back, so that the wall makes no mass and no momentum along itself.
@kernel function mirror!(fb, ub, us, wut, wm, wl, wb, @Const(wa), @Const(wk), @Const(wkw), @Const(gk), @Const(gw), @Const(fa), @Const(ua), @Const(flag), @Const(wc), @Const(wq), @Const(wn), @Const(ws), @Const(wsw), @Const(wys), leak::T, p::Par{T}, N) where T
    w = @index(Global, Linear)
    @inbounds begin
        c = Int(wc[w]); nx, ny, nz, sh = Int(p.nx), Int(p.ny), Int(p.nz), Int(p.sh); c0 = c - 1; i = c0 % nx + 1; j = (c0 ÷ nx) % ny + 1; k = c0 ÷ (nx*ny) + 1; h = T(0.5); free = p.wall == Int32(9)
        n1, n2, n3, yc, area = wn[1, w], wn[2, w], wn[3, w], wn[4, w], wn[5, w]
        fo = ntuple(q -> fa[c + N*(q - 1)], Val(Q)); dr, mx, my, mz, Pf = moments(fo); rho = dr + one(T); u1 = mx/rho; u2 = my/rho; u3 = mz/rho; un = u1*n1 + u2*n2 + u3*n3
        # the law's friction from the sampled speed
        smp(d) = (v = zero(T); Base.Cartesian.@nexprs 8 m -> (v += wsw[m, w]*ua[Int(ws[m, w]) + d*N]); v)
        v1 = us[1, w] + p.tf*(smp(0) - us[1, w]); v2 = us[2, w] + p.tf*(smp(1) - us[2, w]); v3 = us[3, w] + p.tf*(smp(2) - us[3, w]); us[1, w] = v1; us[2, w] = v2; us[3, w] = v3
        vn = v1*n1 + v2*n2 + v3*n3; w1 = v1 - vn*n1; w2 = v2 - vn*n2; w3 = v3 - vn*n3; U = sqrt(w1*w1 + w2*w2 + w3*w3) + T(1e-12); t1 = w1/U; t2 = w2/U; t3 = w3/U
        ut = utau_of(U, wys[w], p.nu, wut[w]); wut[w] = ut; y1 = max(yc, h)*ut/p.nu; y2 = y1 + ut/p.nu; sl = ut*max(T(2)*(uplus(y2) - uplus(y1)) - ut/p.nu*duplus(y2), T(0.1)*ut/p.nu*duplus(y1))
        s = free ? zero(T) : sl; nut = free ? p.nu : max(p.nu, ut*ut/max(sl, T(1e-12))); tw = free ? zero(T) : ut*ut; tau = T(3)*nut + h; om = one(T)/tau
        # first and second slopes along the wall, in the directions b1 and b2: D_r_a, r = 1, 2 (first), 3, 4, 5 (11, 12, 22), a = the three speeds and the density; the law's own logarithm taken out
        big = abs(n2) < T(.9); b21 = big ? -n2*n1 : one(T) - n1*n1; b22 = big ? one(T) - n2*n2 : -n1*n2; b23 = big ? -n2*n3 : -n1*n3; z0 = one(T)/sqrt(b21*b21 + b22*b22 + b23*b23); b21 *= z0; b22 *= z0; b23 *= z0; b11 = b22*n3 - b23*n2; b12 = b23*n1 - b21*n3; b13 = b21*n2 - b22*n1
        Base.Cartesian.@nexprs 4 a -> Base.Cartesian.@nexprs 6 r -> D_r_a = zero(T)
        for m in 1:57; o = Int(gk[m, w]); o > 0 || continue; Base.Cartesian.@nexprs 6 r -> (z_r = gw[6*(m-1)+r, w]); Base.Cartesian.@nexprs 4 a -> (va = ua[o + (a-1)*N]; Base.Cartesian.@nexprs 6 r -> (D_r_a += z_r*va)); end
        if !free; Base.Cartesian.@nexprs 6 r -> (z_r = gw[342+r, w]*ut; D_r_1 -= z_r*t1; D_r_2 -= z_r*t2; D_r_3 -= z_r*t3); end
        D = (D_1_1, D_2_1, D_3_1, D_4_1, D_5_1, D_1_2, D_2_2, D_3_2, D_4_2, D_5_2, D_1_3, D_2_3, D_3_3, D_4_3, D_5_3, D_1_4, D_2_4, D_3_4, D_4_4, D_5_4); B1 = (b11, b12, b13); B2 = (b21, b22, b23); fs = T(MI[7]); e1_ = fs*(D_6_1 - u1); e2_ = fs*(D_6_2 - u2); e3_ = fs*(D_6_3 - u3); bt = T(MI[10]); wb[9, w] = wa[9, w] + bt*(e1_ - wa[9, w]); wb[10, w] = wa[10, w] + bt*(e2_ - wa[10, w]); wb[11, w] = wa[11, w] + bt*(e3_ - wa[11, w]); g1_ = zero(T); g2_ = zero(T); g3_ = zero(T)
        Base.Cartesian.@nexprs 24 m -> (if wkw[m, w] > zero(T); kc = Int(wk[m, w]); za = T(MI[9])*wkw[m, w]*wn[5, kc]; g1_ += za*wa[9, kc]; g2_ += za*wa[10, kc]; g3_ += za*wa[11, kc]; end)      # the fit's bias over the stretch of wall in the last step, taken out: the fit may smooth the wall cells' speeds, not feed them
        f1 = u1 + e1_ - g1_; f2 = u2 + e2_ - g2_; f3 = u3 + e3_ - g3_; f4 = dr + fs*(D_6_4 - dr); fn = f1*n1 + f2*n2 + f3*n3      # what the solid side is made from: the fit's value at the cell in place of the cell's own (fs = 1)
        gs = T(MI[3])
        ks = T(MI[2])*rho*(one(T) - tau)*T(2/3)                                               # stress after the collision for a unit strain
        zz = -rho*tau/T(3)*s; al = (zz*T(2)*t1*n1, zz*T(2)*t2*n2, zz*T(2)*t3*n3, zz*(t1*n2 + t2*n1), zz*(t1*n3 + t3*n1), zz*(t2*n3 + t3*n2)); a0 = ntuple(_ -> zero(T), Val(6)); kl = one(T) - om; pf = pineq(dr, rho, u1, u2, u3, Pf)
        tn = across(ntuple(q -> pf[q] - kl*al[q], Val(6)), n1, n2, n3); h11 = ks*(D[1]*b11 + D[6]*b12 + D[11]*b13); h22 = ks*(D[2]*b21 + D[7]*b22 + D[12]*b23); h12 = ks*h*(D[1]*b21 + D[6]*b22 + D[11]*b23 + D[2]*b11 + D[7]*b12 + D[12]*b13); h33 = -h11 - h22      # stress after the collision from the fit's slopes
hs = (h11*b11*b11 + h22*b21*b21 + T(2)*h12*b11*b21 + h33*n1*n1 + kl*al[1], h11*b12*b12 + h22*b22*b22 + T(2)*h12*b12*b22 + h33*n2*n2 + kl*al[2], h11*b13*b13 + h22*b23*b23 + T(2)*h12*b13*b23 + h33*n3*n3 + kl*al[3], h11*b11*b12 + h22*b21*b22 + h12*(b11*b22 + b21*b12) + h33*n1*n2 + kl*al[4], h11*b11*b13 + h22*b21*b23 + h12*(b11*b23 + b21*b13) + h33*n1*n3 + kl*al[5], h11*b12*b13 + h22*b22*b23 + h12*(b12*b23 + b22*b13) + h33*n2*n3 + kl*al[6])
a2 = MI[4] == 3 ? hs : T(MI[4]) > zero(T) ? pf : ntuple(q -> kl*al[q], Val(6)); a3 = T(MI[4]) > zero(T) && MI[4] != 3 ? tn : a0      # the measured stress after the collision, its shear across the wall beyond the law's mirrored
        # density, speeds and stress one link back: moved along the wall by (x1, x2) with the first and second slopes; the speed along the wall on the law's slope, the normal speed mirrored
        ghost(cx, cy, cz, sc) = begin; cn = cx*n1 + cy*n2 + cz*n3; x1 = -gs*(cx*B1[1] + cy*B1[2] + cz*B1[3]); x2 = -gs*(cx*B2[1] + cy*B2[2] + cz*B2[3]); y1_ = h*x1*x1*T(MI[6]); y2_ = x1*x2*T(MI[6]); y3_ = h*x2*x2*T(MI[6])
            mv(o) = x1*D[o+1] + x2*D[o+2] + y1_*D[o+3] + y2_*D[o+4] + y3_*D[o+5]; d1 = mv(0); d2 = mv(5); d3 = mv(10); d4 = mv(15); dn = d1*n1 + d2*n2 + d3*n3
            # change of the strain along the wall from the second slopes; across the wall by continuity
            on(o, B) = D[o]*B[1] + D[o+5]*B[2] + D[o+10]*B[3]; s11 = x1*on(3, B1) + x2*on(4, B1); s22 = x1*on(4, B2) + x2*on(5, B2); s12 = h*(x1*on(4, B1) + x2*on(5, B1) + x1*on(3, B2) + x2*on(4, B2)); e11 = ks*s11; e22 = ks*s22; e12 = ks*s12; e33 = -e11 - e22
            dg = cn - yc; al_ = -(on(1, B1) + on(2, B2) + s11 + s22); vg = (MI[1] == 2 ? -al_*dg : MI[1] == 1 ? -(fn + dn)*min(dg/yc, one(T)) - al_*max(dg - yc, zero(T)) : -(fn + dn)*min(dg/yc, one(T))) - fn - dn      # normal speed behind the wall, dg from it: mirrored as far as the cell's own distance, beyond that with the slope continuity gives
            sy(p, q) = e11*B1[p]*B1[q] + e22*B2[p]*B2[q] + e12*(B1[p]*B2[q] + B2[p]*B1[q]) + e33*(p == 1 ? n1 : p == 2 ? n2 : n3)*(q == 1 ? n1 : q == 2 ? n2 : n3)
            od = one(T) + (MI[4] == 2 ? min(dg/yc, T(2)) : one(T)); (f4 + d4, f1 + d1 + vg*n1 - sc*cn*t1, f2 + d2 + vg*n2 - sc*cn*t2, f3 + d3 + vg*n3 - sc*cn*t3, (a2[1] - od*a3[1] + sy(1, 1), a2[2] - od*a3[2] + sy(2, 2), a2[3] - od*a3[3] + sy(3, 3), a2[4] - od*a3[4] + sy(1, 2), a2[5] - od*a3[5] + sy(1, 3), a2[6] - od*a3[6] + sy(2, 3))); end
        fr = ntuple(Val(Q)) do q
            if wq[OPP[q], w] == zero(T); fa[at(i - CX[q], j - CY[q], k - CZ[q], nx, ny, nz, sh) + N*(q - 1)]
            else; cx = T(CX[q]); cy = T(CY[q]); cz = T(CZ[q]); st = ghost(cx, cy, cz, s); popq(cx, cy, cz, T(WT[q]), st[1], st[1] + one(T), st[2], st[3], st[4], st[5], one(T)); end; end
        # what the stretch of wall passed in the last step beyond its mean stream m
        E1 = zero(T); E2 = zero(T); E3 = zero(T); E4 = zero(T); m1 = zero(T); m2 = zero(T); m3 = zero(T); m4 = zero(T)
        Base.Cartesian.@nexprs 24 m -> (z9 = wkw[m, w]*area; if z9 > zero(T); kc = Int(wk[m, w]); E1 += z9*wa[1, kc]; E2 += z9*wa[2, kc]; E3 += z9*wa[3, kc]; E4 += z9*wa[4, kc]; za = wkw[m, w]*wn[5, kc]; m1 += za*wa[5, kc]; m2 += za*wa[6, kc]; m3 += za*wa[7, kc]; m4 += za*wa[8, kc]; end)
        # through the links: mass, the law's share of the momentum, and what the cell's own stream along the wall passes (not the exchange with the neighbours along the wall: that is no loss)
        q1 = u1 - un*n1; q2 = u2 - un*n2; q3 = u3 - un*n3; dm = zero(T); thq = zero(T); L1 = zero(T); L2 = zero(T); L3 = zero(T); M1 = zero(T); M2 = zero(T); M3 = zero(T); thm = zero(T)
        Base.Cartesian.@nexprs 19 q -> (if wq[q, w] != zero(T); ex = T(CX[q]); ey = T(CY[q]); ez = T(CZ[q]); wt = T(WT[q]); go = fo[q]; gi = fr[OPP[q]]; dm += go - gi;
            en = ex*n1 + ey*n2 + ez*n3; et = ex*t1 + ey*t2 + ez*t3; law = -T(3)*wt*rho*s*en*et + T(9)*wt*(one(T) - om)*(ex*ex*al[1] + ey*ey*al[2] + ez*ez*al[3] + T(2)*(ex*ey*al[4] + ex*ez*al[5] + ey*ez*al[6]))      # speed difference and stress of the law across the wall
            sg = ghost(-ex, -ey, -ez, zero(T)); if T(MI[11]) > zero(T); law = gi - popq(-ex, -ey, -ez, wt, sg[1], sg[1] + one(T), sg[2], sg[3], sg[4], ntuple(z -> sg[5][z] - kl*al[z], Val(6)), one(T)); end      # the law's share exactly: what arrives, less what would arrive without friction (its squares too: on a stair they do not cancel)
            M1 += ex*law; M2 += ey*law; M3 += ez*law; mm = popq(ex, ey, ez, wt, dr, rho, q1, q2, q3, a0, zero(T)) + popq(-ex, -ey, -ez, wt, dr, rho, q1, q2, q3, a0, zero(T)) - popq(ex, ey, ez, wt, m4, m4 + one(T), m1, m2, m3, a0, zero(T)) - popq(-ex, -ey, -ez, wt, m4, m4 + one(T), m1, m2, m3, a0, zero(T)); L1 += ex*mm; L2 += ey*mm; L3 += ez*mm; thm += T(6)*wt*(rho*(ex*q1 + ey*q2 + ez*q3) - (m4 + one(T))*(ex*m1 + ey*m2 + ez*m3)); thq += T(3)*wt*(rho*(ex*q1 + ey*q2 + ez*q3) + (sg[1] + one(T))*(ex*sg[2] + ey*sg[3] + ez*sg[4] - (ex*n1 + ey*n2 + ez*n3)*(sg[2]*n1 + sg[3]*n2 + sg[4]*n3))); end)
        Ln = L1*n1 + L2*n2 + L3*n3; wb[1, w] = L1 - Ln*n1; wb[2, w] = L2 - Ln*n2; wb[3, w] = L3 - Ln*n3; wb[4, w] = thm;  wb[5, w] = q1; wb[6, w] = q2; wb[7, w] = q3; wb[8, w] = dr
        ps = (one(T) - T(MI[8]))*dm + T(MI[8])*thq; wl[w] = ps - E4; Mn = M1*n1 + M2*n2 + M3*n3; wm[1, w] = tw*area*t1; wm[2, w] = tw*area*t2; wm[3, w] = tw*area*t3
        fw = Base.setindex(fr, fr[1] + dm - ps + E4 + leak, 1)
        FF = (p.Fx + M1 - Mn*n1 - tw*area*t1 + E1, p.Fy + M2 - Mn*n2 - tw*area*t2 + E2, p.Fz + M3 - Mn*n3 - tw*area*t3 + E3)
d9, x9, y9, z9_, P9 = moments(fw); r9 = d9 + one(T); p9 = pineq(d9, r9, (x9 + h*FF[1])/r9, (y9 + h*FF[2])/r9, (z9_ + h*FF[3])/r9, P9); b9 = across(p9, n1, n2, n3); sb = T(min(MI[5], 1)); gn1 = D[1]*n1 + D[6]*n2 + D[11]*n3; gn2 = D[2]*n1 + D[7]*n2 + D[12]*n3; wx = MI[5] == 2 ? -rho*tau/T(3) : zero(T); o1 = wx*(gn1*b11 + gn2*b21); o2 = wx*(gn1*b12 + gn2*b22); o3 = wx*(gn1*b13 + gn2*b23)      # shear across the wall of a normal speed that changes along the wall
un_ = (T(2)*o1*n1, T(2)*o2*n2, T(2)*o3*n3, o1*n2 + o2*n1, o1*n3 + o3*n1, o2*n3 + o3*n2); p8 = ntuple(q -> p9[q] + sb*(al[q] + un_[q] - b9[q]), Val(6))
out, dv, _, ux, uy, uz = collide(fw, om, zero(T), p8, FF)
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)] = out[q]
        ub[c] = ux; ub[c+N] = uy; ub[c+2N] = uz; ub[c+3N] = dv
    end
end

mutable struct State{T,A,B,I,M,J}; p::Par{T}; N::Int; nw::Int; fa::A; fb::A; ua::A; ub::A; flag::B; wc::I; wq::M; wn::M; ws::J; wsw::M; wys::A; us::M; wut::A; wm::M; be; step::Int; kb; kw; wl::A; wa::M; wb::M; wk::J; wkw::M; wtg::M; near::I; gk::J; gw::M; end

"""
    setup(sd; nx, ny, nz, sh, nu, F, wall, sample, tf, sgs, csgs, sigma, u0, backend, T)

`sd(x, y, z)`: signed distance to the wall, positive in the fluid, periodic with the box; `sample`: distance of the sampling point from the wall in cells (at least the cell's own); `mix`: height in cells over which the near-wall mixing length fades (0: none); `u0(x, y, z)`: starting velocity.
"""
function setup(sd; nx, ny, nz, sh=0, nu, F=(0., 0., 0.), wall=:force, sample=2.5, tf=1., sgs=:wale, csgs=0.5, sigma=1., mix=2., sw=0., stretch=8., mixlaw=true, u0=(x, y, z) -> (0., 0., 0.), backend=CPU(), T=Float32)
    N = nx*ny*nz; ctr(i, j, k) = (i - .5, j - .5, k - .5); L(i, j, k) = at(i, j, k, nx, ny, nz, sh); flag = zeros(UInt8, N); S = [sd(ctr(i, j, k)...) for i in 1:nx, j in 1:ny, k in 1:nz]; fluid = vec(S .> 0)
    W = Int[]; for k in 1:nz, j in 1:ny, i in 1:nx; c = L(i, j, k); fluid[c] || continue; edge = any(q -> !fluid[L(i + CX[q], j + CY[q], k + CZ[q])], 2:Q); flag[c] = edge ? 0x02 : mix > 0 && S[c] < min(3mix, 7.8) ? UInt8(2 + clamp(round(Int, 32S[c]), 1, 253)) : 0x01; edge && push!(W, c); end
    nw = length(W); wq = zeros(Q, nw); wn = zeros(5, nw); ws = zeros(Int32, 8, nw); wsw = zeros(8, nw); wys = zeros(nw)
    for (w, c) in enumerate(W)
        i = (c - 1) % nx + 1; j = ((c - 1) ÷ nx) % ny + 1; k = (c - 1) ÷ (nx*ny) + 1; x = ctr(i, j, k); s0 = S[c]; e = 1e-3; g = [(sd((x .+ e .* v)...) - sd((x .- e .* v)...))/2e for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]; g ./= sqrt(sum(abs2, g)); a = zeros(3)
        for q in 2:Q; v = (CX[q], CY[q], CZ[q]); fluid[L((i, j, k) .+ v...)] && continue; lo, hi = 0., 1.; for _ in 1:40; m = (lo + hi)/2; sd((x .+ m .* v)...) > 0 ? (lo = m) : (hi = m); end; wq[q, w] = clamp((lo + hi)/2, 1e-3, 1.); a .+= WT[q] .* v; end
        wn[1:3, w] = g; wn[4, w] = max(s0, .1); wn[5, w] = wall in (:ghost, :ghostfree, :law, :lawfree, :mirror, :mirrorfree) ? -6*sum(a .* g) : 6*sqrt(sum(abs2, a)); d = max(sample, s0); y = x .+ (d - s0) .* Tuple(g); b = floor.(Int, y .+ .5); r = y .+ .5 .- b; tot = 0.
        for m in 0:7; o = (m & 1, (m >> 1) & 1, (m >> 2) & 1); q = b .+ o; cc = L(q...); z = prod(o[n] == 1 ? r[n] : 1 - r[n] for n in 1:3); fluid[cc] || (z = 0.); ws[m+1, w] = z > 0 ? cc : c; wsw[m+1, w] = z; tot += z; end
        tot > .3 || error("the sampling point of cell $((i, j, k)) lies in the wall"); wsw[:, w] ./= tot; wys[w] = d; end
    # the stretch of wall of each wall cell: wall cells of the same plane y whose normal is alike, within `stretch` cells along the wall, a hat's weights; divided by the weighted area
    wk = zeros(Int32, 24, nw); wkw = zeros(24, nw)
    if wall in (:ghost, :ghostfree, :law, :lawfree, :mirror, :mirrorfree); of = Dict(c => w for (w, c) in enumerate(W)); Rk = ceil(Int, stretch)
        for (w, c) in enumerate(W); i = (c - 1) % nx + 1; j = ((c - 1) ÷ nx) % ny + 1; k = (c - 1) ÷ (nx*ny) + 1; V = Tuple{Float64,Int}[]
            for dk in -Rk:Rk, di in -Rk:Rk; o = get(of, L(i + di, j, mod1(k + dk, nz)), 0); (o == 0 || sum(wn[1:3, w] .* wn[1:3, o]) < .7) && continue; al = abs(-di*wn[3, w] + dk*wn[1, w]); ac = abs(di*wn[1, w] + dk*wn[3, w]); (al >= stretch || ac > 3) && continue; push!(V, (1 - al/stretch, o)); end
            sort!(V; rev=true); V = V[1:min(24, length(V))]; A = sum(v[1]*wn[5, v[2]] for v in V); for (m, v) in enumerate(V); wk[m, w] = v[2]; wkw[m, w] = v[1]/A; end; end; end
    near = zeros(Int32, N)                                                                # the wall cell nearest to each cell the near-wall mixing length reaches
    if mixlaw && mix > 0; ofw = Dict(c => w for (w, c) in enumerate(W)); for k in 1:nz, j in 1:ny, i in 1:nx; c = L(i, j, k); flag[c] > 0x02 || continue; x = ctr(i, j, k); e = 1e-3; g = [(sd((x .+ e .* v)...) - sd((x .- e .* v)...))/2e for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]; g ./= sqrt(sum(abs2, g)); y = x .- (S[c] - .5) .* Tuple(g); b = round.(Int, y .+ .5); best = Inf
            for dk in -2:2, dj in -1:1, di in -2:2; o = b .+ (di, dj, dk); w = get(ofw, L(o[1], mod1(o[2], ny), mod1(o[3], nz)), 0); w == 0 && continue; r2 = sum(abs2, (o .- .5) .- y); r2 < best && (best = r2; near[c] = w); end; near[c] > 0 || error("no wall cell near $((i, j, k))"); end; end
    wtg = zeros(57, nw)
    if wall in (:ghost, :ghostfree, :law, :lawfree); for (w, c) in enumerate(W); i = (c - 1) % nx + 1; j = ((c - 1) ÷ nx) % ny + 1; k = (c - 1) ÷ (nx*ny) + 1; g = wn[1:3, w]; ax = abs(g[2]) < .9 ? [0., 1., 0.] : [1., 0., 0.]; b2 = ax .- sum(ax .* g) .* g; b2 ./= sqrt(sum(abs2, b2)); b1 = [b2[2]*g[3] - b2[3]*g[2], b2[3]*g[1] - b2[1]*g[3], b2[1]*g[2] - b2[2]*g[1]]
            M = zeros(18, 4); r = zeros(18); lg = zeros(18); for m in 1:18; v = [CX[m+1], CY[m+1], CZ[m+1]]; o = L((i, j, k) .+ Tuple(v)...); fluid[o] || continue; dd = S[o] - S[c]; r[m] = 1/sqrt(sum(abs2, v)); lg[m] = 2.5log(max(S[o], .1)/max(S[c], .1)); M[m, :] = r[m] .* [sum(v .* b1), sum(v .* b2), dd, dd^2/2]; end
            P = pinv(M; rtol=1e-6); for m in 1:18, d in 1:3; wtg[3(m-1)+d, w] = (b1[d]*P[1, m] + b2[d]*P[2, m])*r[m]; wtg[54+d, w] += wtg[3(m-1)+d, w]*lg[m]; end; end; end
    # first and second slopes along the wall for the mirror wall: full quadratic fit over the fluid cells within 2.3 cells, and its value at the cell; 343-348: those of the law's logarithm at unit friction speed
    gk = zeros(Int32, 57, nw); gw = zeros(348, nw)
    if wall in (:mirror, :mirrorfree); near3 = [(a, b, d) for a in -2:2, b in -2:2, d in -2:2 if a^2 + b^2 + d^2 < 5.3][:]; for (w, c) in enumerate(W); i = (c - 1) % nx + 1; j = ((c - 1) ÷ nx) % ny + 1; k = (c - 1) ÷ (nx*ny) + 1; g = wn[1:3, w]; ax = abs(g[2]) < .9 ? [0., 1., 0.] : [1., 0., 0.]; b2 = ax .- sum(ax .* g) .* g; b2 ./= sqrt(sum(abs2, b2)); b1 = [b2[2]*g[3] - b2[3]*g[2], b2[3]*g[1] - b2[1]*g[3], b2[1]*g[2] - b2[2]*g[1]]
            nd = Tuple{Int,NTuple{3,Int},Float64}[]; for v in near3; o = L(i + v[1], mod1(j + v[2], ny), mod1(k + v[3], nz)); fluid[o] && abs(S[o] - S[c]) < 1.45 && push!(nd, (o, v, S[o] - S[c])); end; length(nd) <= 57 || error("$(length(nd)) cells in the fit")
            M = zeros(length(nd), 10); r = zeros(length(nd)); lg = zeros(length(nd)); for (m, (o, v, dd)) in enumerate(nd); x1 = sum(v .* b1); x2 = sum(v .* b2); r[m] = 1/(.2 + sum(abs2, v))^WP; lg[m] = 2.5log(max(S[o], .1)/max(S[c], .1)); M[m, :] = r[m] .* [1., x1, x2, dd, x1^2/2, x1*x2, x2^2/2, x1*dd, x2*dd, dd^2/2]; end
            P = pinv(M; rtol=1e-6); for m in 1:length(nd); gk[m, w] = nd[m][1]; for (d, col) in enumerate((2, 3, 5, 6, 7, 1)); z = P[col, m]*r[m]; gw[6(m-1)+d, w] = z; gw[342+d, w] += z*lg[m]; end; end; end; end
# the cells' areas are scaled so that they add up to the wall's own area when the caller asks for it (area!)
    f = zeros(T, N*Q); u = zeros(T, 4N); us = zeros(T, 3, nw)
    for k in 1:nz, j in 1:ny, i in 1:nx; c = L(i, j, k); fluid[c] || continue; v = T.(u0(ctr(i, j, k)...)); q = populations(zero(T), one(T), v..., ntuple(_ -> zero(T), 6), zero(T)); for m in 1:Q; f[c+N*(m-1)] = q[m]; end; u[c], u[c+N], u[c+2N] = v; end
    for w in 1:nw, m in 1:8, d in 1:3; us[d, w] += T(wsw[m, w])*u[ws[m, w]+(d-1)*N]; end
    wa0 = zeros(T, 11, nw); for (w, c) in enumerate(W); v = [u[c], u[c+N], u[c+2N]]; g = wn[1:3, w]; wa0[5:7, w] = v .- sum(v .* g) .* g; end
    up(a) = (b = KernelAbstractions.allocate(backend, eltype(a), size(a)); copyto!(b, a); b)
    p = Par{T}(nx, ny, nz, sh, nu, sigma, Dict(:none => 0, :wale => 1, :vreman => 2)[sgs], csgs, F..., Dict(:noslip => 0, :slip => 1, :force => 2, :free => 3, :ghost => 4, :ghostfree => 5, :law => 6, :lawfree => 7, :mirror => 8, :mirrorfree => 9)[wall], tf, mix, sw)
    State{T,typeof(up(f)),typeof(up(flag)),typeof(up(Int32.(W))),typeof(up(T.(wq))),typeof(up(ws))}(p, N, nw, up(f), up(f), up(u), up(u), up(flag), up(Int32.(W)), up(T.(wq)), up(T.(wn)), up(ws), up(T.(wsw)), up(T.(wys)), up(us), up(fill(T(1e-3), nw)), up(zeros(T, 3, nw)), backend, 0, bulk!(backend), p.wall >= Int32(8) ? mirror!(backend) : p.wall >= Int32(4) ? ghost!(backend) : wall!(backend), up(zeros(T, nw)), up(wa0), up(wa0), up(wk), up(T.(wkw)), up(T.(wtg)), up(near), up(gk), up(T.(gw)))
end
"Scale the wall cells' areas so that they add up to `total` (cells squared)."
function area!(s::State, total); w = Array(s.wn); w[5, :] .*= total/sum(w[5, :]); copyto!(s.wn, w); s; end
function step!(s::State, n=1)
    for _ in 1:n
        s.kb(s.fb, s.ub, s.fa, s.ua, s.flag, s.near, s.wut, s.p, s.N; ndrange=s.N)
        if s.nw > 0 && s.p.wall >= Int32(8); leak = sum(s.wl)/s.nw; s.kw(s.fb, s.ub, s.us, s.wut, s.wm, s.wl, s.wb, s.wa, s.wk, s.wkw, s.gk, s.gw, s.fa, s.ua, s.flag, s.wc, s.wq, s.wn, s.ws, s.wsw, s.wys, leak, s.p, s.N; ndrange=s.nw); s.wa, s.wb = s.wb, s.wa
        elseif s.nw > 0 && s.p.wall >= Int32(4); leak = sum(s.wl)/s.nw; s.kw(s.fb, s.ub, s.us, s.wut, s.wm, s.wl, s.wb, s.wa, s.wk, s.wkw, s.wtg, s.fa, s.ua, s.flag, s.wc, s.wq, s.wn, s.ws, s.wsw, s.wys, leak, s.p, s.N; ndrange=s.nw); s.wa, s.wb = s.wb, s.wa
        elseif s.nw > 0; s.kw(s.fb, s.ub, s.us, s.wut, s.wm, s.fa, s.ua, s.flag, s.wc, s.wq, s.wn, s.ws, s.wsw, s.wys, s.p, s.N; ndrange=s.nw); end
        s.fa, s.fb = s.fb, s.fa; s.ua, s.ub = s.ub, s.ua; s.step += 1
    end; KernelAbstractions.synchronize(s.be); s
end
mass(s::State) = (f = Array(s.fa); g = Array(s.flag); m = 0.; for q in 0:Q-1, c in 1:s.N; g[c] == 0 || (m += Float64(f[c+q*s.N])); end; m + count(!=(0), g))
velocity(s::State) = reshape(Array(s.ua)[1:3s.N], Int(s.p.nx), Int(s.p.ny), Int(s.p.nz), 3)
end
