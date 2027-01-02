# The fused pull-stream and collide step of one level over its real octs (DESIGN.md section 5, step 2).
# For every fluid slot: gather the 19 populations from the neighbour slots by the pull rule; directions flagged in
# the slot's `special` mask are supplied by the Bouzidi rule (the opposite link is cut) or by the condition of a domain
# face (the source is a boundary slot); then the subgrid viscosity from the previous step's velocity, the
# collision, and the write of the post-collision populations, velocity and density into the B buffers.
# Momentum exchange of the cut links, and its moment, are accumulated per thread when `collect` is on.
#
# Since 14 Nov 2026 the plain fluid cells of an oct are stepped together, eight lanes of a SIMD vector (kernel.jl);
# cells with a special direction are stepped one by one with the same arithmetic.

"""
Gradient of the stored velocity (buffer A) by central differences over the 6 face neighbours. Beyond a mirror plane
(`mirrors`) stands the cell's own velocity with the component across the plane reversed, beyond a wall (`walls`) the
reversed velocity, which puts the wall's zero on the face. An inlet, outlet or free-stream face gives no neighbour: the
difference is then one-sided, over one cell. A solid neighbour holds zero velocity.
"""
@inline velocity_gradient(Lv::OctLevel, mirrors::UInt8, walls::UInt8, u::Array{T,3}, k::Int, o::Int) where T = velocity_gradient(Lv.onbr, Lv.kind, Lv.face, mirrors, walls, u, k, o)
@inline function velocity_gradient(onbr::Matrix{Int32}, kind::Matrix{UInt8}, face::Matrix{UInt8}, mirrors::UInt8, walls::UInt8, u::Array{T,3}, k::Int, o::Int) where T
    own = (u[k, 1, o], u[k, 2, o], u[k, 3, o])
    # the velocity on that side and whether there is one
    @inline function at(dx, dy, dz)
        ni, nk = neighbour_slot(k, dx, dy, dz)
        no = onbr[ni, o]
        no == 0 && return own, false
        kind[nk, no] == K_BOUNDARY || return (u[nk, 1, no], u[nk, 2, no], u[nk, 3, no]), true
        m = face[nk, no]
        m & mirrors != 0x00 && return (dx == 0 ? own[1] : -own[1], dy == 0 ? own[2] : -own[2], dz == 0 ? own[3] : -own[3]), true
        m & walls != 0x00 && return (-own[1], -own[2], -own[3]), true
        own, false
    end
    @inline function slope(p, m)
        h = p[2] && m[2] ? T(0.5) : one(T)
        h * (p[1][1] - m[1][1]), h * (p[1][2] - m[1][2]), h * (p[1][3] - m[1][3])
    end
    gx = slope(at(1, 0, 0), at(-1, 0, 0)); gy = slope(at(0, 1, 0), at(0, -1, 0)); gz = slope(at(0, 0, 1), at(0, 0, -1))
    (gx[1], gx[2], gx[3], gy[1], gy[2], gy[3], gz[1], gz[2], gz[3])
end

"The open-face forms: equilibrium at the face state plus the bounce-back of the own non-equilibrium (regularised-inlet form)."
@inline function face_dirichlet(cond::Symbol, j::Int, fo::NTuple{Q,T}, rho::T, ux::T, uy::T, uz::T, uin::NTuple{3,T}) where T
    i = OPP[j]
    usq = ux * ux + uy * uy + uz * uz
    if cond == :inlet
        vx, vy, vz = uin; vsq = vx * vx + vy * vy + vz * vz
        return feq_shifted(j, rho, vx, vy, vz, vsq) + (fo[i] - feq_shifted(i, rho, ux, uy, uz, usq))
    elseif cond == :outlet
        return feq_shifted(j, one(T), ux, uy, uz, usq) + (fo[i] - feq_shifted(i, rho, ux, uy, uz, usq))
    else   # :freestream
        vx, vy, vz = uin; vsq = vx * vx + vy * vy + vz * vz
        return feq_shifted(j, one(T), vx, vy, vz, vsq) + (fo[i] - feq_shifted(i, rho, ux, uy, uz, usq))
    end
end

"""
Population j arriving at slot (k, o) from a domain-face boundary slot whose `mask` names the faces it lies beyond,
from the cell's own post-collision populations (all local): inlet, outlet, freestream, noslip, ground. An edge or
corner slot touches several faces (DESIGN.md A7): a wall among them bounces back; else an open face among them imposes
the freestream equilibrium (the outlet's own-velocity form fed back on itself at the outlet's edges and grew a reversed
jet there). `fo` are the cell's own shifted post-collision populations of the previous step.

What arrives through mirror planes alone is not made here but read from the mirrored neighbour (`arriving`), and a
symmetry plane is taken out of `mask` beforehand: where it meets another face, that face's rule holds, as in the
whole model.
"""
@inline function face_population(mask::UInt8, faces::NTuple{6,Symbol}, walls::UInt8, j::Int, fo::NTuple{Q,T}, rho::T, ux::T, uy::T, uz::T, uin::NTuple{3,T}) where T
    i = OPP[j]
    if count_ones(mask) == 1
        f = trailing_zeros(mask) + 1
        cond = @inbounds faces[f]
        (cond == :noslip || cond == :ground) && return fo[i]       # bounce-back
        return face_dirichlet(cond, j, fo, rho, ux, uy, uz, uin)
    end
    (mask & walls) != 0x00 && return fo[i]
    face_dirichlet(:freestream, j, fo, rho, ux, uy, uz, uin)
end

"The viscosity of a cell: the wall model's viscosity where the cell has one (`numin` > 0), else the molecular plus subgrid one (the same selection for a scalar and for lanes)."
@inline _cell_viscosity(total, numin) = _select(numin > zero(numin), numin + zero(total), total + zero(numin))

"""
The collision of the eight cells of an oct from their arriving populations: the subgrid viscosity and the HRR
moment from the previous step's velocity (central differences over the face neighbours, as `velocity_gradient`),
then `collide_q19`. `numin` is the wall model's viscosity per lane (zero where none), which replaces the molecular
plus subgrid one in those lanes when the level has a wall model (`walled`). Returns the lanes and (drho, rho, u);
no positivity safeguard.
"""
@inline function collide_lanes(fv::NTuple{Q,Vec{8,T}}, uprev::Vector{T}, rhoprev::Vector{T}, nb::NTuple{27,Int}, o::Int, nu::T, omega0::T,
                               sgs_code::Int, cw::T, cs::T, cv::T, sigma::T, F::NTuple{3,T}, forced::Bool, numin::Vec{8,T}, walled::Bool) where T
    z = zero(Vec{8,T})
    if sgs_code != 0 || sigma != one(T)
        g = gradient_lanes(uprev, nb)
        nut = sgs_code == 1 ? nu_wale(g, cw) : sgs_code == 2 ? nu_smagorinsky(g, cs) : sgs_code == 3 ? nu_vreman(g, cv) : z
        omega = omega_of(walled ? _cell_viscosity(nu + nut, numin) : nu + nut)
        pfd = sigma != one(T) ? pi_fd_from_gradient(g, (@inbounds vload(Vec{8,T}, rhoprev, 1 + 8 * (o - 1))), one(T) / omega) : (z, z, z, z, z, z)
        return collide_q19(fv, omega, sigma, pfd, F, forced)
    end
    collide_q19(fv, walled ? omega_of(_cell_viscosity(nu + z, numin)) : Vec{8,T}(omega0), sigma, (z, z, z, z, z, z), F, forced)
end

"The arrays and settings of one level's step that the one-by-one gather of a cell reads."
struct StepContext{T}
    fin::Array{T,3}
    uprev::Array{T,3}
    rhoprev::Matrix{T}
    onbr::Matrix{Int32}
    kind::Matrix{UInt8}
    special::Matrix{UInt32}
    cutidx::Matrix{Int32}
    bface::Matrix{UInt8}
    cut_off::Vector{Int32}
    cut_dir::Vector{UInt8}
    cut_tri::Vector{Int32}
    qdir::Matrix{Float32}            # per cut cell, q of the cut link per direction
    okdir::Matrix{Bool}              # and whether the Bouzidi partner is a plain fluid slot
    faces::NTuple{6,Symbol}
    mirrors::UInt8                   # the faces that mirror the flow (symmetry, slip), those of them that are symmetry planes, and the walls
    symmetry::UInt8
    walls::UInt8
    origin::Matrix{Int32}
    dx::Float64
    uinlet::NTuple{3,T}
    collect::Bool
    scale::Float64
    wm::Bool                         # the wall model (walls.jl)
    pressure_gradient::Bool
    nu::T
    wm_n::Matrix{T}
    wm_y::Vector{T}
    wm_ref::Vector{Int32}
    wm_yref::Vector{T}
    wm_d::Matrix{T}
    wm_us::Matrix{T}
    wm_eps::T
    utau::Vector{T}
    sgs_code::Int                    # the subgrid model (the wall cell keeps at least its viscosity)
    cw::T
    cs::T
    cv::T
end

"""
Gradient of the stored density by central differences over the six face neighbours; a missing neighbour, or one
that carries no fluid state (solid, boundary, unused), contributes the slot's own density (one-sided).
"""
@inline function density_gradient(onbr::Matrix{Int32}, kind::Matrix{UInt8}, rho::Matrix{T}, k::Int, o::Int) where T
    own = @inbounds rho[k, o]
    @inline function at(dx, dy, dz)
        ni, nk = neighbour_slot(k, dx, dy, dz)
        no = @inbounds onbr[ni, o]
        no == 0 && return own
        kd = @inbounds kind[nk, no]
        (kd == K_FLUID || kd == K_GHOST || kd == K_COVERED) ? (@inbounds rho[nk, no]) : own
    end
    h = T(0.5)
    h * (at(1, 0, 0) - at(-1, 0, 0)), h * (at(0, 1, 0) - at(0, -1, 0)), h * (at(0, 0, 1) - at(0, 0, -1))
end

"""
The wall model of cut cell `ci` (slot k of oct o; walls.jl) from the previous step's velocity and density: the slip
velocity of the wall and the viscosity of the cell's collision, both averaged in time; zeros where the cell has no
model. The friction velocity is kept as the next step's starting value.
"""
@inline function wall_slip(c::StepContext{T}, ci::Int, k::Int, o::Int) where T
    z = zero(T)
    (c.wm && ci != 0) || return z, z, z, z
    @inbounds begin
        nx = c.wm_n[1, ci]; ny = c.wm_n[2, ci]; nz = c.wm_n[3, ci]
        (nx == z && ny == z && nz == z) && return z, z, z, z
        r = Int(c.wm_ref[ci])
        rk = r == 0 ? k : slot_k(r); ro = r == 0 ? o : slot_oct(r)
        ux = c.uprev[rk, 1, ro]; uy = c.uprev[rk, 2, ro]; uz = c.uprev[rk, 3, ro]
        un = ux * nx + uy * ny + uz * nz
        tx = ux - un * nx; ty = uy - un * ny; tz = uz - un * nz
        speed = sqrt(tx * tx + ty * ty + tz * tz)
        moving = speed > T(1e-12)
        e = c.wm_eps
        # the adverse part of the pressure gradient along the sampled flow, (1/rho) dp/ds with p = rho / 3, averaged in time
        P = z
        if c.pressure_gradient
            gx, gy, gz = density_gradient(c.onbr, c.kind, c.rhoprev, rk, ro)
            now = moving ? max(z, (tx * gx + ty * gy + tz * gz) / (T(3) * c.rhoprev[rk, ro] * speed)) : z
            P = c.wm_us[5, ci] + e * (now - c.wm_us[5, ci])
            c.wm_us[5, ci] = P
        end
        # the cell's own tangential velocity and its molecular plus subgrid viscosity
        vx = c.uprev[k, 1, o]; vy = c.uprev[k, 2, o]; vz = c.uprev[k, 3, o]
        vn = vx * nx + vy * ny + vz * nz
        cx = vx - vn * nx; cy = vy - vn * ny; cz = vz - vn * nz
        own = sqrt(cx * cx + cy * cy + cz * cz)
        g = c.sgs_code == 0 ? (z, z, z, z, z, z, z, z, z) : velocity_gradient(c.onbr, c.kind, c.bface, c.mirrors, c.walls, c.uprev, k, o)
        nusgs = c.nu + (c.sgs_code == 1 ? nu_wale(g, c.cw) : c.sgs_code == 2 ? nu_smagorinsky(g, c.cs) : c.sgs_code == 3 ? nu_vreman(g, c.cv) : z)
        ut, ulaw, nunow = moving ? wall_model(speed, c.wm_yref[ci], c.nu, nusgs, c.wm_y[ci], P, c.utau[ci]) : (z, z, nusgs)
        c.utau[ci] = ut
        nubar = c.wm_us[4, ci]
        nubar = nubar > z ? nubar + e * (nunow - nubar) : nunow
        s = own > T(1e-12) ? min(own, wall_slip_speed(ulaw, ut, c.wm_y[ci], nubar)) / own : z
        wx = c.wm_us[1, ci] + e * (s * cx - c.wm_us[1, ci]); wy = c.wm_us[2, ci] + e * (s * cy - c.wm_us[2, ci]); wz = c.wm_us[3, ci] + e * (s * cz - c.wm_us[3, ci])
        c.wm_us[1, ci] = wx; c.wm_us[2, ci] = wy; c.wm_us[3, ci] = wz; c.wm_us[4, ci] = nubar
        # the wall velocity is kept normal to the cell's link sum: the wall term then adds no mass (walls.jl)
        dx = c.wm_d[1, ci]; dy = c.wm_d[2, ci]; dz = c.wm_d[3, ci]; dd = dx * dx + dy * dy + dz * dz
        a = dd > z ? (wx * dx + wy * dy + wz * dz) / dd : z
        return wx - a * dx, wy - a * dy, wz - a * dz, nubar
    end
end

"Population `dir` of the cell at the offset (dx, dy, dz) from slot (k, o), read through the mirror planes."
@inline function population_at(c::StepContext{T}, k::Int, o::Int, dx, dy, dz, dir::Int) where T
    no, nk, axes = mirrored_neighbour(c.onbr, c.kind, c.bface, c.mirrors, k, o, dx, dy, dz)
    @inbounds c.fin[nk, mirrored_direction(axes, dir), no]
end

"""
The momentum exchange of the cut links of cell `ci` (slot (k, o)), (f_i* + f_j(t+1)) c_i per link with i toward the
wall, added to `acc`: per triangle, the cuts without a triangle in the last column but one, and in the last column the moment
about the origin of the domain, each force taken at the place of its cut. A cut on the image of the body, beyond a mirror
plane, is booked where it belongs, on the body, with the force mirrored back.
"""
function collect_forces!(acc::Matrix{Float64}, c::StepContext{T}, ci::Int, k::Int, o::Int, fo::NTuple{Q,T}, f::NTuple{Q,T}) where T
    nc = size(acc, 2); off = slot_offset(k)
    @inbounds for li in c.cut_off[ci]:c.cut_off[ci + 1]-1
        i = Int(c.cut_dir[li]); j = OPP[i]; q = c.qdir[i, ci]
        mom = c.scale * Float64(fo[i] + f[j]); tr = Int(c.cut_tri[li])
        axes = cut_image_axes(c.onbr, c.kind, c.bface, c.mirrors, k, o, i, q)
        ci3 = (CX[i], CY[i], CZ[i])
        F = ntuple(a -> has_axis(axes, a) ? -mom * ci3[a] : mom * ci3[a], 3)
        # the cut in metres; its image lies 1 - q of the link from the cell across the plane
        p = ntuple(a -> (Int(c.origin[a, o]) + off[a] + 0.5 + (has_axis(axes, a) ? 1 - Float64(q) : Float64(q)) * ci3[a]) * c.dx, 3)
        col = tr > 0 ? tr : nc - 1
        acc[1, col] += F[1]; acc[2, col] += F[2]; acc[3, col] += F[3]
        acc[1, nc] += p[2] * F[3] - p[3] * F[2]; acc[2, nc] += p[3] * F[1] - p[1] * F[3]; acc[3, nc] += p[1] * F[2] - p[2] * F[1]
    end
    nothing
end

"""
The 19 populations arriving at fluid slot (k, o) by the pull rule, and the wall model's viscosity of the cell
(zero where none). Directions flagged in the slot's `special` mask are supplied by the Bouzidi rule (the opposite link
is cut), with the wall term of the slip velocity where the wall model is on; else the source is a boundary slot: behind
mirror planes the mirrored population of the next cell along the plane, behind any other face that face's condition.
The momentum exchange of the cut links is added to `acc` when collecting.
"""
@inline function arriving(c::StepContext{T}, k::Int, o::Int, acc::Matrix{Float64}) where T
    fin = c.fin; onbr = c.onbr
    sp = @inbounds c.special[k, o]
    # (the closures carry their own @inbounds: a run without --check-bounds=no would pay a bounds check per
    # gathered population)
    sp == 0 && return ntuple(j -> (@inbounds fin[SRC_CHILD[k, j], j, onbr[SRC_OFF[k, j], o]]), Val(Q)), zero(T)
    fo = ntuple(j -> (@inbounds fin[k, j, o]), Val(Q))        # own post-collision populations
    rho0, ux0, uy0, uz0 = @inbounds (c.rhoprev[k, o], c.uprev[k, 1, o], c.uprev[k, 2, o], c.uprev[k, 3, o])
    ci = Int(@inbounds c.cutidx[k, o])
    wx, wy, wz, numin = wall_slip(c, ci, k, o)
    moving = !(wx == zero(T) && wy == zero(T) && wz == zero(T))
    f = ntuple(Val(Q)) do j
        @inbounds if (sp >> (j - 1)) & UInt32(1) == 0
            fin[SRC_CHILD[k, j], j, onbr[SRC_OFF[k, j], o]]
        else
            i = OPP[j]
            q = ci == 0 ? -one(T) : T(c.qdir[i, ci])
            if q < zero(T)
                # not cut, so the source is a boundary slot
                so, sk, axes = mirrored_neighbour(onbr, c.kind, c.bface, c.mirrors, k, o, -CX[j], -CY[j], -CZ[j])
                if axes != 0x00
                    fin[sk, mirrored_direction(axes, j), so]
                else
                    face_population(c.bface[sk, so] & ~c.symmetry, c.faces, c.walls, j, fo, rho0, ux0, uy0, uz0, c.uinlet)
                end
            else
                # the link opposite to j is cut: Bouzidi from the own populations and the partner;
                # a wall moving at u_w returns -6 w_i rho (c_i . u_w) with the reflected population
                ok = c.okdir[i, ci]
                wt = moving ? T(6) * T(WT[i]) * rho0 * (T(CX[i]) * wx + T(CY[i]) * wy + T(CZ[i]) * wz) : zero(T)
                if !ok
                    fo[i] - wt
                elseif q < T(0.5)
                    T(2) * q * fo[i] + (one(T) - T(2) * q) * population_at(c, k, o, -CX[i], -CY[i], -CZ[i], i) - wt
                else
                    inv2q = one(T) / (T(2) * q)
                    inv2q * fo[i] + (one(T) - inv2q) * fo[j] - inv2q * wt
                end
            end
        end
    end
    c.collect && ci != 0 && collect_forces!(acc, c, ci, k, o, fo, f)
    f, numin
end

"The arriving populations of an oct with the lanes `vm` replaced by the scratch lanes, and the wall-model viscosity of those lanes (zero elsewhere)."
@inline function patch_lanes(fv::NTuple{Q,Vec{8,T}}, scr::Vector{T}, vm::UInt8) where T
    vm == 0x00 && return fv, zero(Vec{8,T})
    pm = lane_mask(vm)
    ntuple(j -> vifelse(pm, (@inbounds vload(Vec{8,T}, scr, 8 * (j - 1) + 1)), fv[j]), Val(Q)), vifelse(pm, (@inbounds vload(Vec{8,T}, scr, 8 * Q + 1)), zero(Vec{8,T}))
end

"""
One step of level `l`: read buffers A (f, u, rho), write buffers B (g, v, rhob). `collect` turns the per-triangle
force accumulation on. The cells of an oct are collided together, eight lanes of a vector: the plain fluid cells
pull their populations as vectors; a cell with a special direction (a cut link) has its arriving populations
gathered one by one (`arriving`) and joins the oct's collision. Cells beside a domain face, and every cell of an
oct in which the positivity safeguard is needed, are stepped one by one with the same arithmetic.
"""
function step_level!(st::State{T}, l::Int; collect::Bool=false, scale::Float64=1.0) where T
    Lv = st.mesh.levels[l]; S = st.levels[l]; cfg = st.cfg
    fin = S.f; fout = S.g; uin_a = S.u; vout = S.v; rho_a = S.rho; rhob = S.rhob
    finv = vec(fin); foutv = vec(fout); uinv = vec(uin_a); voutv = vec(vout); rhoav = vec(rho_a); rhobv = vec(rhob)
    onbr = Lv.onbr
    nu = S.nu; omega0 = S.omega
    sgs = cfg.numerics.sgs; cw = T(cfg.numerics.c_wale); cs = T(cfg.numerics.c_smagorinsky); cv = T(2.5 * cfg.numerics.c_smagorinsky^2)
    sgs_code = sgs == :wale ? 1 : sgs == :smagorinsky ? 2 : sgs == :vreman ? 3 : 0
    sigma = T(cfg.numerics.hrr_sigma)
    need_gradient = sgs_code != 0 || sigma != one(T)
    uinlet = (st.u_inlet * st.inlet_dir[1], st.u_inlet * st.inlet_dir[2], st.u_inlet * st.inlet_dir[3])
    usq_inlet = uinlet[1] * uinlet[1] + uinlet[2] * uinlet[2] + uinlet[3] * uinlet[3]
    # a uniform body force given in finest-level lattice units scales with dt_l^2 / dx_l = 2^(L - l) on level l
    Fs = 2.0^(nlevels(st.mesh) - l)
    F = (T(cfg.numerics.body_force[1] * Fs), T(cfg.numerics.body_force[2] * Fs), T(cfg.numerics.body_force[3] * Fs))
    forced = !(F[1] == zero(T) && F[2] == zero(T) && F[3] == zero(T))
    # absorbing layers (state.jl, `sponge_field`): the blend toward the freestream equilibrium of this step
    sponge = S.sponge; spv = vec(sponge); osponge = S.osponge; sponge_on = !isempty(sponge)
    feq_inf = ntuple(i -> feq_shifted(i, one(T), uinlet[1], uinlet[2], uinlet[3], usq_inlet), Val(Q))
    real_octs = S.real_octs; chunks = S.chunks; fmask = S.fmask; smask = S.smask; vmask = S.vmask; scratch = S.scratch
    walled = S.wm_on; mirrors = mirror_faces(cfg.mesh.faces); walls = wall_faces(cfg.mesh.faces)
    ctx = StepContext{T}(fin, uin_a, rho_a, onbr, Lv.kind, Lv.special, Lv.cutidx, Lv.face, Lv.cut_off, Lv.cut_dir, Lv.cut_tri, S.cut_qdir, S.cut_okdir,
                         cfg.mesh.faces, mirrors, symmetry_faces(cfg.mesh.faces), walls, Lv.origin, Lv.dx, uinlet, collect, scale,
                         walled, cfg.walls.pressure_gradient, nu, S.wm_n, S.wm_y, S.wm_ref, S.wm_yref, S.wm_d, S.wm_us, T(1 / max(1, cfg.walls.filter_steps)), S.tau_w,
                         sgs_code, cw, cs, cv)
    tri_acc = st.thread_tri
    vector_on = VECTOR_STEP[]
    # whole octs of the large levels are written with streaming stores (no read of the destination line first);
    # the lanes are 32 bytes apart from the start of the buffer, which must itself be aligned
    streaming = STREAMING_STORES[] && length(foutv) >= STREAMING_MIN[] && UInt(pointer(foutv)) % 32 == 0
    @threads :static for t in 1:length(chunks)
        acc = tri_acc[t]; scr = scratch[t]
        @inbounds for oi in chunks[t]
            o = Int(real_octs[oi])
            fm = fmask[oi]; vm = vector_on ? vmask[oi] : 0x00
            vlanes = vector_on ? (fm | vm) : 0x00
            vector_done = false
            if vlanes != 0x00
                nb = neighbour_octs(onbr, o)
                if vm != 0x00
                    for k in 1:8
                        (vm >> (k - 1)) & 0x01 == 0x01 || continue
                        fk, nk = arriving(ctx, k, o, acc)
                        for j in 1:Q; scr[k + 8 * (j - 1)] = fk[j]; end
                        scr[k + 8 * Q] = nk
                    end
                end
                fv, numin = patch_lanes(pull_populations(finv, nb), scr, vm)
                outv, drv, rhov, uxv, uyv, uzv = collide_lanes(fv, uinv, rhoav, nb, o, nu, omega0, sgs_code, cw, cs, cv, sigma, F, forced, numin, walled)
                m = lane_mask(vlanes)
                if !any(below_floor(outv) & m)
                    ib = 152 * (o - 1); i8 = 1 + 8 * (o - 1); i24 = 1 + 24 * (o - 1)
                    if sponge_on && osponge[oi]
                        sv = vload(Vec{8,T}, spv, i8); keepv = one(T) - sv
                        if vlanes == 0xff
                            for j in 1:Q; vstore(keepv * outv[j] + sv * feq_inf[j], foutv, ib + 1 + 8 * (j - 1)); end
                        else
                            for j in 1:Q; vstore(keepv * outv[j] + sv * feq_inf[j], foutv, ib + 1 + 8 * (j - 1), m); end
                        end
                    elseif vlanes == 0xff && streaming
                        for j in 1:Q; vstorent(outv[j], foutv, ib + 1 + 8 * (j - 1)); end
                    elseif vlanes == 0xff
                        for j in 1:Q; vstore(outv[j], foutv, ib + 1 + 8 * (j - 1)); end
                    else
                        for j in 1:Q; vstore(outv[j], foutv, ib + 1 + 8 * (j - 1), m); end
                    end
                    if vlanes == 0xff
                        vstore(uxv, voutv, i24); vstore(uyv, voutv, i24 + 8); vstore(uzv, voutv, i24 + 16); vstore(rhov, rhobv, i8)
                    else
                        vstore(uxv, voutv, i24, m); vstore(uyv, voutv, i24 + 8, m); vstore(uzv, voutv, i24 + 16, m); vstore(rhov, rhobv, i8, m)
                    end
                    vector_done = true
                end
            end
            # the cells stepped one by one: those beside a domain face, and every fluid cell of an oct that needs
            # the safeguard (its special lanes are already gathered in the scratch, with their forces collected)
            lanes = vector_done ? (smask[oi] & ~vm) : (smask[oi] | fm)
            lanes == 0x00 && continue
            for k in 1:8
                (lanes >> (k - 1)) & 0x01 == 0x01 || continue
                gathered = (vm >> (k - 1)) & 0x01 == 0x01
                f, nk = gathered ? (ntuple(j -> (@inbounds scr[k + 8 * (j - 1)]), Val(Q)), scr[k + 8 * Q]) : arriving(ctx, k, o, acc)
                # subgrid viscosity and HRR moment from the previous step's velocity
                gradient = need_gradient ? velocity_gradient(Lv, mirrors, walls, uin_a, k, o) : (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
                nut = sgs_code == 1 ? nu_wale(gradient, cw) : sgs_code == 2 ? nu_smagorinsky(gradient, cs) : sgs_code == 3 ? nu_vreman(gradient, cv) : zero(T)
                omega = walled ? omega_of(_cell_viscosity(nu + nut, nk)) : need_gradient ? omega_of(nu + nut) : omega0
                pfd = sigma != one(T) ? pi_fd_from_gradient(gradient, rho_a[k, o], one(T) / omega) : (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
                fo2, rho, ux, uy, uz = collide_rr(f, omega, sigma, pfd, F)
                s = sponge_on ? sponge[k, o] : zero(T)
                if s != zero(T)
                    for j in 1:Q; fout[k, j, o] = (one(T) - s) * fo2[j] + s * feq_inf[j]; end
                else
                    for j in 1:Q; fout[k, j, o] = fo2[j]; end
                end
                vout[k, 1, o] = ux; vout[k, 2, o] = uy; vout[k, 3, o] = uz; rhob[k, o] = rho
            end
        end
    end
    nothing
end

"Swap the A and B buffers of a level after its step."
function swap_buffers!(S::LevelState)
    S.f, S.g = S.g, S.f; S.u, S.v = S.v, S.u; S.rho, S.rhob = S.rhob, S.rho
    S
end

"Reduce the per-thread accumulators into st.tri_force, st.forces (the triangles and the cuts without one) and st.moment (lattice units of the level stepped), then clear them."
function reduce_forces!(st::State)
    fill!(st.tri_force, 0.0); fill!(st.moment, 0.0); nt = size(st.tri_force, 2)
    unassigned = zeros(3)
    for acc in st.thread_tri
        st.tri_force .+= @view acc[:, 1:nt]; unassigned .+= @view acc[:, nt + 1]; st.moment .+= @view acc[:, nt + 2]; fill!(acc, 0.0)
    end
    st.forces .= vec(sum(st.tri_force; dims=2)) .+ unassigned
    st
end
