# Mixed-inverse design: XFOIL's QDES menu (xqdes.f: QDES, MIXED, GAMLIN, SMOOQ, GAMQSP, QINCOM; xpanel.f: PSILIN with its
# geometry sensitivities).
#
# The surface speed is prescribed on one segment of the section and the shape of that segment is found; the rest of the section
# keeps its shape and its speed is found. The method is the panel method of the analysis: linear vorticity panels, a stream
# function equal to one constant at every node, the Kutta condition. Inside the segment the unknown of a node is its
# displacement along the local normal; outside, its surface speed. Two (with cpxx: four) free parameters are added to the
# prescribed speed so that the two end nodes of the segment stay where they are (and, with cpxx, so that the second difference
# of the speed at the segment's ends is kept).
#
# Everything here is new and separate: no analysis path calls it. The arithmetic is Float64; XFOIL's is single precision, so
# its own iteration stops on round-off (speed changes of 5e-4 to 1e-3 at the trailing-edge nodes) where this one converges.
#
# Nodes run as in XFOIL: from the upper trailing edge round the nose to the lower trailing edge. Speeds are over the free-stream
# speed, positive on the upper surface (in the direction of decreasing node index they are positive: XFOIL's sign).

const _QDES_BWT = 0.1          # distance of the internal control point ahead of a sharp trailing edge (fraction of a panel)
const _QDES_DN_TOL = 5.0e-5    # XFOIL's convergence: largest normal displacement
const _QDES_DQ_TOL = 5.0e-4    # XFOIL's convergence: largest speed change outside the segment
const _QDES_SMOOTH = 0.002     # XFOIL's smoothing length (fraction of the outline length)

"""
    MixedInverse

A mixed-inverse design session (XFOIL's QDES). Made by [`mixed_inverse`](@ref). Fields of interest: `x`, `y` (the current
section's nodes), `gam` (its incompressible surface speed over the free-stream speed), `qspec` (the prescribed incompressible
speed), `i1`, `i2` (the target segment's end nodes), `qdof` (the four free parameters of the prescribed speed), `cl`, `cm`
(of the current speed), `cl_spec`, `cm_spec` (of the prescribed speed on the current section), `converged`, `iterations`,
`history` (per Newton iteration: the largest normal displacement and speed change and the lift).
"""
mutable struct MixedInverse
    name::String
    x::Vector{Float64}
    y::Vector{Float64}
    alpha::Float64
    mach::Float64
    s::Vector{Float64}
    xp::Vector{Float64}
    yp::Vector{Float64}
    chord::Float64
    gam::Vector{Float64}
    psio::Float64
    qgam::Vector{Float64}
    qspec::Vector{Float64}
    sspec::Vector{Float64}
    i1::Int
    i2::Int
    marked::Bool
    qdof::Vector{Float64}
    cpxx::Bool
    cl::Float64
    cm::Float64
    cl_spec::Float64
    cm_spec::Float64
    xb::Vector{Float64}
    yb::Vector{Float64}
    gamb::Vector{Float64}
    psiob::Float64
    qdofb::Vector{Float64}
    saved::Bool
    converged::Bool
    iterations::Int
    history::Vector{NamedTuple{(:dn, :idn, :dq, :idq, :cl),Tuple{Float64,Int,Float64,Int,Float64}}}
end

# Karman-Tsien: XFOIL stores the prescribed speed incompressible and shows it compressible.
_mi_tklam(mach) = (b = sqrt(1 - mach^2); mach^2 / (1 + b)^2)
_mi_qcomp(g, tk) = g * (1 - tk) / (1 - tk * g^2)
function _mi_qincom(qc, tk)
    (tk < 1.0e-4 || abs(qc) < 1.0e-4) && return qc / (1 - tk)
    tmp = 0.5 * (1 - tk) / (qc * tk)
    return tmp * (sqrt(1 + 1 / (tk * tmp^2)) - 1)
end

# Trailing-edge quantities (TECALC) with the derivatives xp, yp given (XFOIL keeps them during one design call).
function _mi_te(x, y, xp, yp, chord)
    n = length(x)
    dxte = x[1] - x[n]; dyte = y[1] - y[n]
    dxs = 0.5 * (-xp[1] + xp[n]); dys = 0.5 * (-yp[1] + yp[n])
    ante = dxs * dyte - dys * dxte
    aste = dxs * dxte + dys * dyte
    dste = sqrt(dxte^2 + dyte^2)
    sharp = dste < 1.0e-4 * chord
    scs, sds = sharp ? (1.0, 0.0) : (ante / dste, aste / dste)
    apte = sharp ? Float64(pi) : atan(-(x[1] - x[n]), y[1] - y[n]) + pi          # APANEL(N) of APCALC
    return (; sharp, scs, sds, apte, xte = 0.5 * (x[1] + x[n]), yte = 0.5 * (y[1] + y[n]))
end

function _mi_chord(x, y, xp, yp, s)
    sle = _lefind(x, xp, y, yp, s)
    xle = _seval(sle, x, xp, s); yle = _seval(sle, y, yp, s)
    return sqrt((0.5 * (x[1] + x[end]) - xle)^2 + (0.5 * (y[1] + y[end]) - yle)^2)
end

# PSILIN without sources: the stream function psi at (xi, yi) and its derivative psi_ni along (nxi, nyi), of the vortex panels
# with node strengths gam, the trailing-edge panel and the free stream. io is the node index when the point is a node (0
# otherwise). Fills dzdg (d psi / d gam_j), dqdg (d psi_ni / d gam_j) and, with geolin, dzdn (d psi / d normal displacement of
# node j) and zq (d psi / d each of the four speed parameters, through the shape functions qf).
function _mi_psilin!(dzdg, dzdn, dqdg, zq, io::Int, xi, yi, nxi, nyi, x, y, nx, ny, gam, qf, te, seps, alfa; geolin::Bool)
    n = length(x)
    fill!(dzdg, 0.0); fill!(dzdn, 0.0); fill!(dqdg, 0.0); fill!(zq, 0.0)
    qopi = 1 / (4 * pi); hopi = 1 / (2 * pi)
    scs = te.scs; sds = te.sds
    psi = 0.0; psi_ni = 0.0
    x1 = x2 = yy = g1 = g2 = t1 = t2 = 0.0
    x1i = x2i = yyi = 0.0
    x1o = x1p = x2o = x2p = yyo = yyp = 0.0
    tepanel = true
    for jo in 1:n
        jp = jo == n ? 1 : jo + 1
        if jo == n && (x[jo] - x[jp])^2 + (y[jo] - y[jp])^2 < seps^2
            tepanel = false
            break
        end
        dso = sqrt((x[jo] - x[jp])^2 + (y[jo] - y[jp])^2)
        dso == 0.0 && continue
        dsio = 1 / dso
        rx1 = xi - x[jo]; ry1 = yi - y[jo]
        rx2 = xi - x[jp]; ry2 = yi - y[jp]
        sx = (x[jp] - x[jo]) * dsio; sy = (y[jp] - y[jo]) * dsio
        x1 = sx * rx1 + sy * ry1
        x2 = sx * rx2 + sy * ry2
        yy = sx * ry1 - sy * rx1
        rs1 = rx1 * rx1 + ry1 * ry1
        rs2 = rx2 * rx2 + ry2 * ry2
        sgn = (1 <= io <= n) ? 1.0 : (yy >= 0 ? 1.0 : -1.0)
        if io != jo && rs1 > 0
            g1 = log(rs1); t1 = atan(sgn * x1, sgn * yy) + (0.5 - 0.5 * sgn) * pi
        else
            g1 = 0.0; t1 = 0.0
        end
        if io != jp && rs2 > 0
            g2 = log(rs2); t2 = atan(sgn * x2, sgn * yy) + (0.5 - 0.5 * sgn) * pi
        else
            g2 = 0.0; t2 = 0.0
        end
        x1i = sx * nxi + sy * nyi
        x2i = sx * nxi + sy * nyi
        yyi = sx * nyi - sy * nxi
        if geolin
            nxo = nx[jo]; nyo = ny[jo]; nxp = nx[jp]; nyp = ny[jp]
            x1o = -((rx1 - x1 * sx) * nxo + (ry1 - x1 * sy) * nyo) * dsio - (sx * nxo + sy * nyo)
            x1p = ((rx1 - x1 * sx) * nxp + (ry1 - x1 * sy) * nyp) * dsio
            x2o = -((rx2 - x2 * sx) * nxo + (ry2 - x2 * sy) * nyo) * dsio
            x2p = ((rx2 - x2 * sx) * nxp + (ry2 - x2 * sy) * nyp) * dsio - (sx * nxp + sy * nyp)
            yyo = ((rx1 + x1 * sy) * nyo - (ry1 - x1 * sx) * nxo) * dsio - (sx * nyo - sy * nxo)
            yyp = -((rx1 - x1 * sy) * nyp - (ry1 + x1 * sx) * nxp) * dsio
        end
        jo == n && break
        # vortex panel
        dxinv = 1 / (x1 - x2)
        psis = 0.5 * x1 * g1 - 0.5 * x2 * g2 + x2 - x1 + yy * (t1 - t2)
        psid = ((x1 + x2) * psis + 0.5 * (rs2 * g2 - rs1 * g1 + x1 * x1 - x2 * x2)) * dxinv
        psx1 = 0.5 * g1
        psx2 = -0.5 * g2
        psyy = t1 - t2
        pdx1 = ((x1 + x2) * psx1 + psis - x1 * g1 - psid) * dxinv
        pdx2 = ((x1 + x2) * psx2 + psis + x2 * g2 + psid) * dxinv
        pdyy = ((x1 + x2) * psyy - yy * (g1 - g2)) * dxinv
        gsum = gam[jp] + gam[jo]
        gdif = gam[jp] - gam[jo]
        psi += qopi * (psis * gsum + psid * gdif)
        dzdg[jo] += qopi * (psis - psid)
        dzdg[jp] += qopi * (psis + psid)
        psni = psx1 * x1i + psx2 * x2i + psyy * yyi
        pdni = pdx1 * x1i + pdx2 * x2i + pdyy * yyi
        psi_ni += qopi * (gsum * psni + gdif * pdni)
        dqdg[jo] += qopi * (psni - pdni)
        dqdg[jp] += qopi * (psni + pdni)
        if geolin
            dzdn[jo] += qopi * gsum * (psx1 * x1o + psx2 * x2o + psyy * yyo) + qopi * gdif * (pdx1 * x1o + pdx2 * x2o + pdyy * yyo)
            dzdn[jp] += qopi * gsum * (psx1 * x1p + psx2 * x2p + psyy * yyp) + qopi * gdif * (pdx1 * x1p + pdx2 * x2p + pdyy * yyp)
            for k in 1:4
                zq[k] += qopi * ((psis - psid) * qf[jo, k] + (psis + psid) * qf[jp, k])
            end
        end
    end
    if tepanel
        jo = n; jp = 1
        apan = te.apte
        psig = 0.5 * yy * (g1 - g2) + x2 * (t2 - apan) - x1 * (t1 - apan)
        pgam = 0.5 * x1 * g1 - 0.5 * x2 * g2 + x2 - x1 + yy * (t1 - t2)
        psigx1 = -(t1 - apan)
        psigx2 = t2 - apan
        psigyy = 0.5 * (g1 - g2)
        pgamx1 = 0.5 * g1
        pgamx2 = -0.5 * g2
        pgamyy = t1 - t2
        psigni = psigx1 * x1i + psigx2 * x2i + psigyy * yyi
        pgamni = pgamx1 * x1i + pgamx2 * x2i + pgamyy * yyi
        sigte = 0.5 * scs * (gam[jp] - gam[jo])
        gamte = -0.5 * sds * (gam[jp] - gam[jo])
        psi += hopi * (psig * sigte + pgam * gamte)
        dzdg[jo] += -hopi * psig * scs * 0.5 + hopi * pgam * sds * 0.5
        dzdg[jp] += hopi * psig * scs * 0.5 - hopi * pgam * sds * 0.5
        psi_ni += hopi * (psigni * sigte + pgamni * gamte)
        dqdg[jo] -= hopi * (psigni * 0.5 * scs - pgamni * 0.5 * sds)
        dqdg[jp] += hopi * (psigni * 0.5 * scs - pgamni * 0.5 * sds)
        if geolin
            dzdn[jo] += hopi * (psigx1 * x1o + psigx2 * x2o + psigyy * yyo) * sigte + hopi * (pgamx1 * x1o + pgamx2 * x2o + pgamyy * yyo) * gamte
            dzdn[jp] += hopi * (psigx1 * x1p + psigx2 * x2p + psigyy * yyp) * sigte + hopi * (pgamx1 * x1p + pgamx2 * x2p + pgamyy * yyp) * gamte
            for k in 1:4
                zq[k] += hopi * psig * 0.5 * (qf[jp, k] - qf[jo, k]) * scs - hopi * pgam * 0.5 * (qf[jp, k] - qf[jo, k]) * sds
            end
        end
    end
    cosa = cos(alfa); sina = sin(alfa)
    psi += cosa * yi - sina * xi
    psi_ni += cosa * nyi - sina * nxi
    return psi, psi_ni
end

# The internal control point of a sharp trailing edge (GGCALC and MIXED): on the bisector, a tenth of the shorter adjacent panel
# ahead of the edge. Returns the point and the direction (-sbis, cbis) along which psi is differentiated.
function _mi_bisector(x, y, xp, yp, te)
    n = length(x)
    ag1 = atan(-yp[1], -xp[1])
    ag2 = _atanc(yp[n], xp[n], ag1)
    abis = 0.5 * (ag1 + ag2)
    cbis = cos(abis); sbis = sin(abis)
    ds1 = sqrt((x[1] - x[2])^2 + (y[1] - y[2])^2)
    ds2 = sqrt((x[n] - x[n - 1])^2 + (y[n] - y[n - 1])^2)
    dsmin = min(ds1, ds2)
    return te.xte - _QDES_BWT * dsmin * cbis, te.yte - _QDES_BWT * dsmin * sbis, -sbis, cbis
end

# The analysis solution on the given nodes (GGCALC + SPECAL at one incidence), in Float64: surface speeds and the constant.
function _mi_direct(x, y, s, xp, yp, chord, alfa)
    n = length(x)
    nx, ny, _, _ = _ncalc(x, y, s)
    te = _mi_te(x, y, xp, yp, chord)
    seps = (s[n] - s[1]) * 1.0e-5
    A = zeros(n + 1, n + 1); b = zeros(n + 1)
    dzdg = zeros(n); dzdn = zeros(n); dqdg = zeros(n); zq = zeros(4)
    gz = zeros(n); qf = zeros(n, 4)
    for i in 1:n
        psi, _ = _mi_psilin!(dzdg, dzdn, dqdg, zq, i, x[i], y[i], nx[i], ny[i], x, y, nx, ny, gz, qf, te, seps, alfa; geolin = false)
        @views A[i, 1:n] .= dzdg
        A[i, n + 1] = -1.0
        b[i] = -psi
    end
    A[n + 1, 1] = 1.0; A[n + 1, n] = 1.0
    if te.sharp
        xbis, ybis, nxb, nyb = _mi_bisector(x, y, xp, yp, te)
        _, qbis = _mi_psilin!(dzdg, dzdn, dqdg, zq, 0, xbis, ybis, nxb, nyb, x, y, nx, ny, gz, qf, te, seps, alfa; geolin = false)
        A[n, :] .= 0.0
        @views A[n, 1:n] .= dqdg
        b[n] = -qbis
    end
    sol = A \ b
    return sol[1:n], sol[n + 1]
end

function _mi_forces(x, y, q, alfa, mach)
    cl, cm, _ = _clcalc_from_surface_speed(x, y, q, rad2deg(alfa); minf = Float64(mach))
    return Float64(cl), Float64(cm)
end

"""
    mixed_inverse(airfoil; alpha = 0, mach = 0, cpxx = false) -> MixedInverse

Start a mixed-inverse design session on the section's own nodes at the incidence `alpha` (degrees): XFOIL's `QDES`. The
prescribed speed starts as the section's own inviscid speed. Then mark a segment ([`set_mixed_segment!`](@ref)), change the
speed on it ([`set_mixed_speed!`](@ref), [`smooth_mixed_speed!`](@ref)) and find the section ([`mixed_airfoil!`](@ref)).
`mach` enters the prescribed speed as XFOIL shows it (Karman-Tsien) and the lift and moment; `cpxx = true` is XFOIL's `CPXX`
(two more free parameters keep the second difference of the speed at the segment's ends).
"""
function mixed_inverse(af::Airfoil; alpha::Real = 0.0, mach::Real = 0.0, cpxx::Bool = false)
    0 <= mach < 1 || throw(ArgumentError("mach must lie in [0, 1)"))
    xv, yv = _xfoil_nodes(af)
    x = Float64.(xv); y = Float64.(yv)
    n = length(x)
    n >= 8 || throw(ArgumentError("mixed-inverse design needs at least 8 nodes"))
    s = Float64.(_scalc(x, y))
    xp = Float64.(_segspl(x, s)); yp = Float64.(_segspl(y, s))
    chord = _mi_chord(x, y, xp, yp, s)
    alfa = deg2rad(Float64(alpha))
    gam, psio = _mi_direct(x, y, s, xp, yp, chord, alfa)
    cl, cm = _mi_forces(x, y, gam, alfa, mach)
    return MixedInverse(af.name, x, y, alfa, Float64(mach), s, xp, yp, chord, gam, psio, copy(gam), copy(gam), s ./ s[n],
        1, n, false, zeros(4), cpxx, cl, cm, cl, cm, copy(x), copy(y), copy(gam), psio, zeros(4), false, false, 0,
        NamedTuple{(:dn, :idn, :dq, :idq, :cl),Tuple{Float64,Int,Float64,Int,Float64}}[])
end

"""
    mixed_speed(m) -> (; s, x, y, q, q_current)

The prescribed speed `q` and the speed `q_current` of the current section, as XFOIL plots them: compressible (Karman-Tsien)
speed over the free-stream speed at each node, with the fractional arc length `s` and the nodes.
"""
function mixed_speed(m::MixedInverse)
    tk = _mi_tklam(m.mach)
    return (; s = copy(m.sspec), x = copy(m.x), y = copy(m.y), q = _mi_qcomp.(m.qspec, tk), q_current = _mi_qcomp.(m.qgam, tk))
end

"""
    set_mixed_segment!(m, i1, i2) -> m

Mark the target segment by its end nodes (XFOIL's `MARK`, which takes them from the cursor). The two end nodes keep their
position; the nodes between them move. The segment may not contain the stagnation point.
"""
function set_mixed_segment!(m::MixedInverse, i1::Integer, i2::Integer)
    a, b = minmax(Int(i1), Int(i2))
    n = length(m.x)
    1 <= a && b <= n || throw(ArgumentError("segment nodes must lie in 1:$n"))
    b - a >= 2 || throw(ArgumentError("the segment needs at least one node between its ends"))
    m.i1 = a; m.i2 = b; m.marked = true
    return m
end

function _mi_spec_forces!(m::MixedInverse)
    m.cl_spec, m.cm_spec = _mi_forces(m.x, m.y, m.qspec, m.alpha, m.mach)
    return m
end

"""
    set_mixed_speed!(m, q) -> m

Prescribe the speed (XFOIL's `MODI`, which takes it from the cursor): `q` is the compressible speed over the free-stream
speed at every node, as [`mixed_speed`](@ref) returns it. Only the values on the target segment matter to the design.
"""
function set_mixed_speed!(m::MixedInverse, q::AbstractVector{<:Real})
    length(q) == length(m.x) || throw(ArgumentError("the speed needs one value per node ($(length(m.x)))"))
    all(isfinite, q) || throw(ArgumentError("the speed must be finite"))
    tk = _mi_tklam(m.mach)
    m.qspec = [_mi_qincom(Float64(v), tk) for v in q]
    return _mi_spec_forces!(m)
end

"""
    smooth_mixed_speed!(m; slope = true) -> m

Smooth the prescribed speed inside the target segment, or everywhere when no segment is marked (XFOIL's `SMOO`): a diffusion
over 0.002 of the outline length with the end values kept. `slope = true` (XFOIL's default; `SLOP` toggles it) also keeps the slope of the
speed at the two ends.
"""
function smooth_mixed_speed!(m::MixedInverse; slope::Bool = true)
    k1 = m.i1; k2 = m.i2
    k2 - k1 >= 2 || throw(ArgumentError("segment is too short to smooth"))
    w8 = m.sspec; q = m.qspec; n = length(q)
    smoosq = (_QDES_SMOOTH * (w8[n] - w8[1]))^2
    w1 = zeros(n); w2 = zeros(n); w3 = zeros(n)
    for i in (k1 + 1):(k2 - 1)
        dsm = w8[i] - w8[i - 1]; dsp = w8[i + 1] - w8[i]; dso = 0.5 * (w8[i + 1] - w8[i - 1])
        w1[i] = smoosq * (-1 / dsm) / dso
        w2[i] = smoosq * (1 / dsp + 1 / dsm) / dso + 1
        w3[i] = smoosq * (-1 / dsp) / dso
    end
    w2[k1] = 1.0; w3[k1] = 0.0; w1[k2] = 0.0; w2[k2] = 1.0
    if slope
        i = k1 + 1
        dsm = w8[i] - w8[i - 1]; dsp = w8[i + 1] - w8[i]; ds = w8[i + 1] - w8[i - 1]
        w1[i] = -1 / dsm - (dsm / ds) / dsm
        w2[i] = 1 / dsm + (dsm / ds) / dsm + (dsm / ds) / dsp
        w3[i] = -(dsm / ds) / dsp
        qspp1 = w1[i] * q[i - 1] + w2[i] * q[i] + w3[i] * q[i + 1]
        i = k2 - 1
        dsm = w8[i] - w8[i - 1]; dsp = w8[i + 1] - w8[i]; ds = w8[i + 1] - w8[i - 1]
        w1[i] = (dsp / ds) / dsm
        w2[i] = -1 / dsp - (dsp / ds) / dsp - (dsp / ds) / dsm
        w3[i] = 1 / dsp + (dsp / ds) / dsp
        qspp2 = w1[i] * q[i - 1] + w2[i] * q[i] + w3[i] * q[i + 1]
        q[k1 + 1] = qspp1
        q[k2 - 1] = qspp2
    end
    d = q[k1:k2]
    _trisol!(w2[k1:k2], w1[k1:k2], w3[k1:k2], d)
    q[k1:k2] .= d
    return _mi_spec_forces!(m)
end

"""
    reset_mixed_speed!(m) -> m

Set the prescribed speed back to the speed of the current section and zero its free parameters (XFOIL's `QSET`).
"""
function reset_mixed_speed!(m::MixedInverse)
    m.qspec = copy(m.qgam)
    fill!(m.qdof, 0.0)
    if !m.marked
        m.i1 = 1; m.i2 = length(m.x)
    end
    return _mi_spec_forces!(m)
end

"""
    mixed_airfoil!(m; iterations = 10) -> Airfoil

Find the section whose speed on the target segment is the prescribed one (XFOIL's `EXEC n`): Newton iterations on the node
displacements inside the segment, the speeds outside it, the stream-function constant and the free parameters of the speed,
until the largest displacement is below 5e-5 and the largest speed change below 5e-4 (XFOIL's limits) or `iterations` are
done; `m.converged` says which. A second call continues from the section reached. The section before the call is kept and
[`restore_mixed_airfoil!`](@ref) returns to it. The delivered speed on the segment is the prescribed one plus the free
parameters' linear (and, with cpxx, end-weighted) terms: read it in `m.gam`.
"""
function mixed_airfoil!(m::MixedInverse; iterations::Integer = 10, name::AbstractString = m.name, tolerance::Bool = true,
        linsolve = (A, b) -> A \ b)   # tolerance = false: all the iterations are done; linsolve: the solver of the Newton system (both for round-off studies)
    m.marked || throw(ArgumentError("mark the target segment first (set_mixed_segment!)"))
    iterations >= 1 || throw(ArgumentError("iterations must be at least 1"))
    n = length(m.x); i1 = m.i1; i2 = m.i2
    for i in i1:(i2 - 1)
        (m.qgam[i] >= 0 && m.qgam[i + 1] < 0) &&
            throw(ArgumentError("the target segment cannot include the stagnation point (between nodes $i and $(i + 1))"))
    end
    m.xb = copy(m.x); m.yb = copy(m.y); m.gamb = copy(m.gam); m.psiob = m.psio; m.qdofb = copy(m.qdof); m.saved = true
    x = m.x; y = m.y; gam = m.gam; qspec = m.qspec; qdof = m.qdof
    xp = m.xp; yp = m.yp                                    # kept during the call, as in XFOIL
    alfa = m.alpha
    s = Float64.(_scalc(x, y))
    qf = zeros(n, 4)
    for i in i1:i2
        fs = (s[i] - s[i1]) / (s[i2] - s[i1])
        qf[i, 1] = 1 - fs
        qf[i, 2] = fs
        if m.cpxx
            qf[i, 3] = exp(-5 * fs)
            qf[i, 4] = exp(-5 * (1 - fs))
        end
        gam[i] = qspec[i] + qdof[1] * qf[i, 1] + qdof[2] * qf[i, 2] + qdof[3] * qf[i, 3] + qdof[4] * qf[i, 4]
    end
    inside(j) = i1 <= j <= i2
    function gamlin!(Q, i, j, coef)                         # GAMLIN
        if inside(j)
            for k in 1:4
                Q[i, n + 1 + k] += coef * qf[j, k]
            end
        else
            Q[i, j] += coef
        end
    end
    dzdg = zeros(n); dzdn = zeros(n); dqdg = zeros(n); zq = zeros(4)
    Q = zeros(n + 5, n + 5); dq = zeros(n + 5)
    m.converged = false
    empty!(m.history)
    te = _mi_te(x, y, xp, yp, m.chord)
    iter = 0
    for it in 1:iterations
        iter = it
        fill!(Q, 0.0); fill!(dq, 0.0)
        nx, ny, _, _ = _ncalc(x, y, s)
        seps = (s[n] - s[1]) * 1.0e-5
        for i in 1:n
            psi, psi_n = _mi_psilin!(dzdg, dzdn, dqdg, zq, i, x[i], y[i], nx[i], ny[i], x, y, nx, ny, gam, qf, te, seps, alfa; geolin = true)
            dzdn[i] += psi_n
            for j in 1:n
                Q[i, j] += inside(j) ? dzdn[j] : dzdg[j]
            end
            dq[i] = m.psio - psi
            Q[i, n + 1] -= 1.0
            for k in 1:4
                Q[i, n + 1 + k] += zq[k]
            end
        end
        dq[n + 1] = -(gam[1] + gam[n])                      # Kutta condition
        gamlin!(Q, n + 1, 1, 1.0)
        gamlin!(Q, n + 1, n, 1.0)
        if te.sharp                                         # zero internal velocity in the trailing-edge corner
            xbis, ybis, nxb, nyb = _mi_bisector(x, y, xp, yp, te)
            _, qbis = _mi_psilin!(dzdg, dzdn, dqdg, zq, 0, xbis, ybis, nxb, nyb, x, y, nx, ny, gam, qf, te, seps, alfa; geolin = false)
            Q[n, :] .= 0.0
            for j in 1:n
                gamlin!(Q, n, j, dqdg[j])
                Q[n, j] = dqdg[j]                           # as XFOIL writes it, also for the nodes inside the segment
            end
            Q[n, n + 1] = 0.0
            dq[n] = -qbis
        end
        Q[n + 2, i1] = 1.0; dq[n + 2] = 0.0                 # the two end nodes of the segment stay
        Q[n + 3, i2] = 1.0; dq[n + 3] = 0.0
        if i1 > 1 && m.cpxx
            res = gam[i1 - 1] - 2 * gam[i1] + gam[i1 + 1] - (qspec[i1 - 1] - 2 * qspec[i1] + qspec[i1 + 1])
            gamlin!(Q, n + 4, i1 - 1, 1.0); gamlin!(Q, n + 4, i1, -2.0); gamlin!(Q, n + 4, i1 + 1, 1.0)
            dq[n + 4] = -res
        else
            Q[n + 4, n + 4] = 1.0; dq[n + 4] = -qdof[3]
        end
        if i2 < n && m.cpxx
            res = gam[i2 - 1] - 2 * gam[i2] + gam[i2 + 1] - (qspec[i2 - 1] - 2 * qspec[i2] + qspec[i2 + 1])
            gamlin!(Q, n + 5, i2 - 1, 1.0); gamlin!(Q, n + 5, i2, -2.0); gamlin!(Q, n + 5, i2 + 1, 1.0)
            dq[n + 5] = -res
        else
            Q[n + 5, n + 5] = 1.0; dq[n + 5] = -qdof[4]
        end
        d = linsolve(Q, dq)
        # XFOIL has no such stop and goes on with a destroyed section (seen when the segment starts at the trailing-edge node of
        # a sharp section): here the session is put back as it was before the call.
        if !all(isfinite, d) || maximum(abs, @view d[i1:i2]) > 0.5 * m.chord
            x .= m.xb; y .= m.yb; gam .= m.gamb; m.psio = m.psiob; qdof .= m.qdofb
            m.cl, m.cm = _mi_forces(x, y, gam, alfa, m.mach)
            m.iterations = it; m.converged = false
            throw(ErrorException("mixed-inverse iteration diverged at iteration $it (a node asked to move by more than half a chord); the section is unchanged"))
        end
        dnmax = 0.0; inmax = 0; dgmax = 0.0; igmax = 0
        for i in 1:n
            if inside(i)
                x[i] += nx[i] * d[i]
                y[i] += ny[i] * d[i]
                if abs(d[i]) > abs(dnmax)
                    dnmax = d[i]; inmax = i
                end
            else
                gam[i] += d[i]
                if abs(d[i]) > abs(dgmax)
                    dgmax = d[i]; igmax = i
                end
            end
        end
        m.psio += d[n + 1]
        for k in 1:4
            qdof[k] += d[n + 1 + k]
        end
        s = Float64.(_scalc(x, y))
        for i in i1:i2
            gam[i] = qspec[i] + qdof[1] * qf[i, 1] + qdof[2] * qf[i, 2] + qdof[3] * qf[i, 3] + qdof[4] * qf[i, 4]
        end
        te = _mi_te(x, y, xp, yp, m.chord)
        m.cl, m.cm = _mi_forces(x, y, gam, alfa, m.mach)
        push!(m.history, (dn = dnmax, idn = inmax, dq = dgmax, idq = igmax, cl = m.cl))
        if tolerance && abs(dnmax) < _QDES_DN_TOL && abs(dgmax) < _QDES_DQ_TOL
            m.converged = true
            break
        end
    end
    m.iterations = iter
    # the new section's splines, chord and speed record (XFOIL after MIXED)
    m.s = Float64.(_scalc(x, y))
    m.xp = Float64.(_segspl(x, m.s)); m.yp = Float64.(_segspl(y, m.s))
    m.chord = _mi_chord(x, y, m.xp, m.yp, m.s)
    m.qgam = copy(gam)
    m.sspec = m.s ./ m.s[n]
    _mi_spec_forces!(m)
    return Airfoil(String(name), copy(x), copy(y))
end

"""
    restore_mixed_airfoil!(m) -> Airfoil

Return to the section before the last [`mixed_airfoil!`](@ref) call (XFOIL's `REST`), with its speed, its stream-function
constant and the free parameters as they were; the prescribed speed is kept.
"""
function restore_mixed_airfoil!(m::MixedInverse)
    m.saved || throw(ArgumentError("no design call to restore from"))
    n = length(m.x)
    m.x = copy(m.xb); m.y = copy(m.yb); m.gam = copy(m.gamb); m.psio = m.psiob; m.qdof = copy(m.qdofb)
    m.s = Float64.(_scalc(m.x, m.y))
    m.xp = Float64.(_segspl(m.x, m.s)); m.yp = Float64.(_segspl(m.y, m.s))
    m.chord = _mi_chord(m.x, m.y, m.xp, m.yp, m.s)
    m.qgam = copy(m.gam)
    m.sspec = m.s ./ m.s[n]
    m.cl, m.cm = _mi_forces(m.x, m.y, m.gam, m.alpha, m.mach)
    m.converged = false; m.iterations = 0; empty!(m.history)
    _mi_spec_forces!(m)
    return Airfoil(m.name, copy(m.x), copy(m.y))
end
