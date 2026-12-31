# Full-inverse design by circle-plane mapping (8 Dec 2026, stage 6 of the XFOIL parity work): XFOIL's MDES. The section is
# mapped to a circle; the logarithm of the surface speed on the circle is a harmonic function P(w) + iQ(w) held as Fourier
# coefficients Cn; a changed speed distribution gives changed coefficients, and the coefficients give the new outline, with the
# trailing-edge gap kept by a Newton correction of the first coefficient (Lighthill's constraints). A port of xmdes.f (SCINIT,
# CNCALC, PIQSUM, FTP, ZCCALC, ZCNORM, ZLEFIND, QCCALC, MAPGEN, PERT, CNFILT, CNSYMM), with its tolerances and its numbers of
# iterations, in Float64 where XFOIL is in single precision. Incompressible (XFOIL's Mach 0). Plain numbers only.
# The object is a design session, changed in place by the functions with "!", as the MDES menu changes XFOIL's state.

const _MDES_NC = 257                                             # XFOIL's number of circle-plane points

"""
    FullInverse

A full-inverse design session on a section (XFOIL's MDES), made by `full_inverse`. Fields for reading: `s` (the fraction of the
outline's length at each of the `nc` circle-plane points, 0 at the upper trailing edge, 1 at the lower), `q` (the specified
speed over the free stream at those points for the incidence `alpha`, radians: positive on the upper surface, negative on the
lower), `cl`, `cm` (of that speed distribution), `hold_cl` (whether the lift, not the incidence, is held: `set_inverse_alpha!`), `x`, `y` (the outline at those points), `cn` (the mapping coefficients C0, C1,
...), `te_gap` (complex, x + iy), `te_angle` (degrees), `converged`.
"""
mutable struct FullInverse
    name::String
    nc::Int
    mc::Int
    mct::Int
    dwc::Float64
    wc::Vector{Float64}
    eiw::Matrix{ComplexF64}
    agte::Float64
    qimold::Float64
    dzte::ComplexF64
    chordz::ComplexF64
    zleold::ComplexF64
    sc::Vector{Float64}
    xcold::Vector{Float64}
    ycold::Vector{Float64}
    zc::Vector{ComplexF64}
    zc_cn::Matrix{ComplexF64}
    piq::Vector{ComplexF64}
    cn::Vector{ComplexF64}
    alpha::Float64
    hold_cl::Bool
    q::Vector{Float64}
    cl::Float64
    cm::Float64
    passes::Int
    converged::Bool
end

function Base.getproperty(m::FullInverse, f::Symbol)
    f === :s && return getfield(m, :sc)
    f === :x && return real.(getfield(m, :zc))
    f === :y && return imag.(getfield(m, :zc))
    f === :te_gap && return getfield(m, :dzte)
    f === :te_angle && return getfield(m, :agte) * 180.0
    return getfield(m, f)
end

Base.show(io::IO, m::FullInverse) = print(io, "FullInverse(", m.name, ": ", m.nc, " circle-plane points, ", m.mc, " coefficients, alpha ",
                                          round(rad2deg(m.alpha); digits = 4), " deg, C_L ", round(m.cl; digits = 5), ")")

# XFOIL's FTP: Fourier coefficients of P(w) + iQ(w) by the trapezium rule
function _mdes_ftp!(m::FullInverse)
    nc = m.nc
    for k in 0:m.mc
        zsum = 0.0 + 0.0im
        for ic in 2:(nc - 1)
            zsum += m.piq[ic] * m.eiw[ic, k + 1]
        end
        m.cn[k + 1] = (0.5 * (m.piq[1] * m.eiw[1, k + 1] + m.piq[nc] * m.eiw[nc, k + 1]) + zsum) * m.dwc / pi
    end
    m.cn[1] *= 0.5
    return m
end

# XFOIL's PIQSUM: P(w) + iQ(w) back from the coefficients
function _mdes_piqsum!(m::FullInverse)
    for ic in 1:m.nc
        zsum = 0.0 + 0.0im
        for k in 0:m.mc
            zsum += m.cn[k + 1] * conj(m.eiw[ic, k + 1])
        end
        m.piq[ic] = zsum
    end
    return m
end

@inline function _mdes_dzdw(m::FullInverse, ic::Int)
    sinw = 2.0 * sin(0.5 * m.wc[ic])
    sinwe = sinw > 0.0 ? sinw^(1.0 - m.agte) : 0.0
    hwc = 0.5 * (m.wc[ic] - pi) * (1.0 + m.agte) - 0.5 * pi
    return sinwe * exp(m.piq[ic] + complex(0.0, hwc))
end

# XFOIL's ZCCALC: the outline z(w) by integrating dz/dw, its sensitivities to the first mtest coefficients, the arc length
function _mdes_zccalc!(m::FullInverse, mtest::Int)
    nc = m.nc
    m.zc[1] = 4.0 + 0.0im
    for k in 1:mtest
        m.zc_cn[1, k] = 0.0
    end
    dzdw1 = _mdes_dzdw(m, 1)
    for ic in 2:nc
        dzdw2 = _mdes_dzdw(m, ic)
        m.zc[ic] = 0.5 * (dzdw1 + dzdw2) * m.dwc + m.zc[ic - 1]
        dz1 = 0.5 * dzdw1 * m.dwc; dz2 = 0.5 * dzdw2 * m.dwc
        for k in 1:mtest
            m.zc_cn[ic, k] = dz1 * conj(m.eiw[ic - 1, k + 1]) + dz2 * conj(m.eiw[ic, k + 1]) + m.zc_cn[ic - 1, k]
        end
        dzdw1 = dzdw2
    end
    m.sc[1] = 0.0
    for ic in 2:nc
        m.sc[ic] = m.sc[ic - 1] + abs(m.zc[ic] - m.zc[ic - 1])
    end
    m.sc ./= m.sc[nc]
    return m
end

# XFOIL's ZLEFIND: the leading edge of z(w), the point whose tangent is normal to the line to the trailing edge
function _mdes_zlefind(m::FullInverse)
    nc = m.nc; ntx = 33
    zte = 0.5 * (m.zc[1] + m.zc[nc])
    dmax = 0.0; icle = 1
    for ic in 1:nc
        d = abs(m.zc[ic] - zte)
        if d > dmax
            dmax = d; icle = ic
        end
    end
    ic1 = max(icle - (ntx - 1) ÷ 2, 1); ic2 = min(icle + (ntx - 1) ÷ 2, nc)
    function slope(ic)
        sinw = 2.0 * sin(0.5 * m.wc[ic]); sinwe = sinw^(1.0 - m.agte)
        hwc = 0.5 * (m.wc[ic] - pi) * (1.0 + m.agte) - 0.5 * pi
        return sinwe * exp(m.piq[ic] + complex(0.0, hwc))
    end
    d1 = slope(ic1); d2 = slope(ic2)
    w = m.wc[ic1:ic2]; xc = real.(m.zc[ic1:ic2]); yc = imag.(m.zc[ic1:ic2])
    xcw = _splind_segment(xc, w; xs1 = real(d1), xs2 = real(d2)); ycw = _splind_segment(yc, w; xs1 = imag(d1), xs2 = imag(d2))
    xte = real(zte); yte = imag(zte)
    wcle = m.wc[icle]; ok = false
    for _ in 1:10
        xle = _seval(wcle, xc, xcw, w); yle = _seval(wcle, yc, ycw, w)
        dxdw = _deval(wcle, xc, xcw, w); dydw = _deval(wcle, yc, ycw, w)
        dxdd = _d2val(wcle, xc, xcw, w); dydd = _d2val(wcle, yc, ycw, w)
        xch = xle - xte; ych = yle - yte
        res = xch * dxdw + ych * dydw
        resw = dxdw * dxdw + dydw * dydw + xch * dxdd + ych * dydd
        dw = -res / resw
        wcle += dw
        if abs(dw) < 1.0e-5
            ok = true; break
        end
    end
    ok || (wcle = m.wc[icle])
    return complex(_seval(wcle, xc, xcw, w), _seval(wcle, yc, ycw, w))
end

# XFOIL's ZCNORM: z(w) scaled and turned to the old chord, leading edge at its old place; sensitivities and C0 follow
function _mdes_zcnorm!(m::FullInverse, mtest::Int)
    nc = m.nc
    zle = _mdes_zlefind(m)
    m.zc .-= zle
    zte = 0.5 * (m.zc[1] + m.zc[nc])
    zte_cn = [0.5 * (m.zc_cn[1, k] + m.zc_cn[nc, k]) for k in 1:mtest]
    for ic in 1:nc
        zcnew = m.chordz * m.zc[ic] / zte
        zc_zte = -zcnew / zte
        m.zc[ic] = zcnew
        for k in 1:mtest
            m.zc_cn[ic, k] = m.chordz * m.zc_cn[ic, k] / zte + zc_zte * zte_cn[k]
        end
    end
    qimoff = -imag(log(m.chordz / zte))
    m.cn[1] -= complex(0.0, qimoff)
    m.zc .+= m.zleold
    return m
end

# XFOIL's EIWSET
function _mdes_eiwset(nc::Int)
    mc = nc ÷ 4; mct = nc ÷ 16; dwc = 2.0 * pi / (nc - 1)
    wc = [dwc * (ic - 1) for ic in 1:nc]
    eiw = Matrix{ComplexF64}(undef, nc, mc + 1)
    for ic in 1:nc
        eiw[ic, 1] = 1.0
        eiw[ic, 2] = exp(complex(0.0, wc[ic]))
    end
    for k in 2:mc, ic in 1:nc
        eiw[ic, k + 1] = eiw[mod(k * (ic - 1), nc - 1) + 1, 2]
    end
    return mc, mct, dwc, wc, eiw
end

# XFOIL's SCINIT: the circle-plane coordinate of the section's points and its mapping coefficients, by iteration
function _mdes_scinit!(m::FullInverse, x, xp, y, yp, s, sle)
    nc = m.nc; n = length(x); ceps = 1.0e-7; seps = 5.0e-7
    m.agte = (atan(xp[n], -yp[n]) - atan(xp[1], -yp[1])) / pi - 1.0
    ag0 = atan(xp[1], -yp[1])
    qim0 = ag0 + 0.5 * pi * (1.0 + m.agte)
    xle = _seval(sle, x, xp, s); yle = _seval(sle, y, yp, s)
    m.dzte = complex(x[1] - x[n], y[1] - y[n])
    m.chordz = complex(0.5 * (x[1] + x[n]) - xle, 0.5 * (y[1] + y[n]) - yle)
    m.zleold = complex(xle, yle)
    cvle = _curv(sle, x, xp, y, yp, s) * s[n]
    dsdwle = max(1.0e-3, 0.5 / abs(cvle))
    tops = sle / s[n]; bots = (s[n] - sle) / s[n]
    half = (nc - 1) ÷ 2 + 1
    wwt = 1.0 - 2.0 * dsdwle / tops
    for ic in 1:half
        m.sc[ic] = tops * (1.0 - cos(wwt * m.wc[ic])) / (1.0 - cos(wwt * pi))
    end
    wwt = 1.0 - 2.0 * dsdwle / bots
    for ic in (half + 1):nc
        m.sc[ic] = 1.0 - bots * (1.0 - cos(wwt * (m.wc[nc] - m.wc[ic]))) / (1.0 - cos(wwt * pi))
    end
    scold = similar(m.sc); m.converged = false; m.passes = 0
    for ipass in 1:30
        m.passes = ipass
        for ic in 1:nc
            sic = s[1] + (s[n] - s[1]) * m.sc[ic]
            dxds = _deval(sic, x, xp, s); dyds = _deval(sic, y, yp, s)
            qim = atan(dxds, -dyds) - 0.5 * (m.wc[ic] - pi) * (1.0 + m.agte) - qim0
            m.piq[ic] = complex(0.0, qim)
        end
        _mdes_ftp!(m)
        m.cn[1] = complex(0.0, imag(m.cn[1]) + qim0)
        _mdes_piqsum!(m)
        scold .= m.sc
        for _ in 1:5
            _mdes_zccalc!(m, 1)
            zle = _mdes_zlefind(m); zte = 0.5 * (m.zc[1] + m.zc[nc])
            dzwt = abs(zte - zle) / abs(m.chordz)
            dcn = -(m.zc[1] - m.zc[nc] - dzwt * m.dzte) / (m.zc_cn[1, 1] - m.zc_cn[nc, 1])
            m.cn[2] += dcn
            _mdes_piqsum!(m)
            abs(dcn) < ceps && break
        end
        dscmax = maximum(abs.(m.sc .- scold))
        if dscmax < seps
            m.converged = true; break
        end
    end
    _mdes_zcnorm!(m, 1)
    m.xcold = real.(m.zc); m.ycold = imag.(m.zc)
    m.qimold = imag(m.cn[1])
    return m
end

# XFOIL's QCCALC at Mach 0: the surface speed of the mapping at an incidence (ispec 1) or at a lift coefficient (ispec 2)
function _mdes_qccalc(m::FullInverse, ispec::Int, alfa::Float64, cl::Float64)
    nc = m.nc; q = zeros(nc); qa = zeros(nc); cm = 0.0; aeps = 5.0e-7
    for _ in 1:10
        alfcir = alfa - imag(m.cn[1])
        for ic in 1:nc
            eppp = exp(-real(m.piq[ic]))
            sinw = 2.0 * sin(0.5 * m.wc[ic])
            sinwe = m.agte == 0.0 ? 1.0 : (sinw > 0.0 ? sinw^m.agte : 0.0)
            q[ic] = 2.0 * cos(0.5 * m.wc[ic] - alfcir) * sinwe * eppp
            qa[ic] = 2.0 * sin(0.5 * m.wc[ic] - alfcir) * sinwe * eppp
        end
        cmt = 0.0 + 0.0im; cft = 0.0 + 0.0im; cft_a = 0.0 + 0.0im
        cp1 = 1.0 - q[1]^2; cpa1 = -2.0 * q[1] * qa[1]
        for ic in 1:nc
            icp = ic == nc ? 1 : ic + 1
            cp2 = 1.0 - q[icp]^2; cpa2 = -2.0 * q[icp] * qa[icp]
            za = (m.zc[icp] + m.zc[ic]) * 0.5 - 0.25; dz = m.zc[icp] - m.zc[ic]
            cmt += -0.5 * (cp1 + cp2) * dz * conj(za) + (cp1 - cp2) * dz * conj(dz) / 12.0
            cft += 0.5 * (cp1 + cp2) * dz
            cft_a += 0.5 * (cpa1 + cpa2) * dz
            cp1 = cp2; cpa1 = cpa2
        end
        eia = exp(complex(0.0, -alfa))
        cft *= eia
        cft_a = cft_a * eia + cft * complex(0.0, -1.0)
        clt = real(cft); clt_a = real(cft_a); cm = real(cmt)
        if ispec == 1
            return (q = q, alpha = alfa, cl = clt, cm = cm)
        end
        dalfa = (cl - clt) / clt_a
        alfa += dalfa
        abs(dalfa) < aeps && return (q = q, alpha = alfa, cl = cl, cm = cm)
    end
    return (q = q, alpha = alfa, cl = cl, cm = cm)
end

# XFOIL's CNCALC: the coefficients from a speed distribution on the circle-plane points
function _mdes_cncalc!(m::FullInverse, qc::AbstractVector{<:Real}, lsymm::Bool)
    nc = m.nc
    length(qc) == nc || throw(ArgumentError("the speed needs $(nc) values, one for each circle-plane point"))
    qcw = _splind_segment(qc, m.wc)
    ic0 = something(findfirst(ic -> qc[ic] < 0.0, 2:nc), nc - 1) + 1
    wcle = _sinvrt(m.wc[ic0], 0.0, qc, qcw, m.wc)
    alfcir = 0.5 * (wcle - pi)
    for ic in 2:(nc - 1)
        cosw = 2.0 * cos(0.5 * m.wc[ic] - alfcir)
        sinw = 2.0 * sin(0.5 * m.wc[ic]); sinwe = sinw^m.agte
        pfun = abs(cosw) < 1.0e-4 ? abs(sinwe / qcw[ic]) : abs(cosw * sinwe / qc[ic])
        m.piq[ic] = complex(log(pfun), 0.0)
    end
    m.piq[1] = 3.0 * m.piq[2] - 3.0 * m.piq[3] + m.piq[4]
    m.piq[nc] = 3.0 * m.piq[nc - 1] - 3.0 * m.piq[nc - 2] + m.piq[nc - 3]
    cnsav = copy(m.cn)
    _mdes_ftp!(m)
    m.cn[1] = complex(0.0, m.qimold)
    if lsymm
        for k in 1:m.mc
            m.cn[k + 1] = complex(2.0 * real(m.cn[k + 1]) - real(cnsav[k + 1]), 0.0)
        end
    end
    _mdes_piqsum!(m)
    return m
end

# the common part of XFOIL's MAPGEN and PERT: the outline from the coefficients, the trailing-edge gap kept by Newton steps on C1
function _mdes_geometry!(m::FullInverse)
    nc = m.nc
    _mdes_piqsum!(m); _mdes_zccalc!(m, m.mct); _mdes_zcnorm!(m, m.mct)
    m.cn[1] = complex(0.0, imag(m.cn[1]))
    m.converged = false
    for _ in 1:10
        dcn = (m.zc[1] - m.zc[nc] - m.dzte) / (m.zc_cn[1, 1] - m.zc_cn[nc, 1])
        m.cn[2] -= dcn
        _mdes_piqsum!(m); _mdes_zccalc!(m, m.mct); _mdes_zcnorm!(m, m.mct)
        if abs(dcn) <= 5.0e-5
            m.converged = true; break
        end
    end
    return m
end

function _mdes_rotation_offset!(m::FullInverse)
    qim0 = atan(m.xcold[2] - m.xcold[1], -(m.ycold[2] - m.ycold[1])) + 0.5 * pi * (1.0 + m.agte)
    m.cn[1] += complex(0.0, qim0 - imag(m.cn[1]))
    return m
end

function _mdes_qspcir!(m::FullInverse)
    r = m.hold_cl ? _mdes_qccalc(m, 2, m.alpha, m.cl) : _mdes_qccalc(m, 1, m.alpha, 0.0)
    m.alpha = r.alpha; m.q = r.q; m.cl = r.cl; m.cm = r.cm
    return m
end

"""
    full_inverse(af; alpha = 0.0, nc = 257) -> FullInverse

Opens a full-inverse design session on the section `af` (XFOIL's MDES): maps its outline to a circle with `nc` points (XFOIL's
number), and sets the specified speed `q` to the section's own inviscid speed at the incidence `alpha` (degrees), `cl` and `cm`
with it. `s`, `q`, `x`, `y` of the result describe that speed along the outline; change the speed with `set_inverse_speed!`,
`filter_inverse_speed!`, `symmetric_inverse_speed!`, the trailing edge with `set_inverse_te!`, a mapping coefficient with
`perturb_inverse_coefficient!`, and take the new section with `inverse_airfoil!`. Incompressible. Plain numbers only.
"""
function full_inverse(af::Airfoil; alpha::Real = 0.0, nc::Int = _MDES_NC)
    (nc >= 33 && isodd(nc)) || throw(ArgumentError("nc must be odd and at least 33"))
    x, y, s, xp, yp = _geom_spline(af)
    x = Float64.(_primal.(x)); y = Float64.(_primal.(y)); s = _scalc(x, y); xp = _segspl(x, s); yp = _segspl(y, s)
    sle = _lefind(x, xp, y, yp, s)
    mc, mct, dwc, wc, eiw = _mdes_eiwset(nc)
    m = FullInverse(af.name, nc, mc, mct, dwc, wc, eiw, 0.0, 0.0, 0.0im, 0.0im, 0.0im, zeros(nc), zeros(nc), zeros(nc),
                    zeros(ComplexF64, nc), zeros(ComplexF64, nc, max(mct, 1)), zeros(ComplexF64, nc), zeros(ComplexF64, mc + 1),
                    deg2rad(float(alpha)), false, zeros(nc), 0.0, 0.0, 0, false)
    _mdes_scinit!(m, x, xp, y, yp, s, sle)
    qg = _mdes_qccalc(m, 1, m.alpha, 0.0).q                       # MAPGAM
    _mdes_cncalc!(m, qg, false)                                   # the coefficients from that speed
    _mdes_qspcir!(m)
    return m
end

"""
    inverse_speed(m; alpha = nothing, cl = nothing) -> (s, q, alpha, cl, cm)

The speed distribution of the session's present mapping at another incidence (degrees) or at a lift coefficient (XFOIL's AQ and
CQ), without changing the session. With neither, the session's own incidence. `alpha` of the result is in degrees.
"""
function inverse_speed(m::FullInverse; alpha = nothing, cl = nothing)
    (alpha !== nothing && cl !== nothing) && throw(ArgumentError("give alpha or cl, not both"))
    r = cl === nothing ? _mdes_qccalc(m, 1, alpha === nothing ? m.alpha : deg2rad(float(alpha)), 0.0) : _mdes_qccalc(m, 2, m.alpha, float(cl))
    return (s = copy(m.sc), q = r.q, alpha = rad2deg(r.alpha), cl = r.cl, cm = r.cm)
end

"""
    set_inverse_alpha!(m; alpha = nothing, cl = nothing) -> m

Moves the session to another incidence (degrees) or to the incidence of a lift coefficient (XFOIL's AQ and CQ): `m.q`, `m.cl`,
`m.cm` become the speed of the present mapping there, and a speed given afterwards is taken as specified at that incidence.
After `cl = ...` the session holds the lift coefficient, as XFOIL does: every later change of the mapping (a filter, a new
speed, a new section) moves `m.alpha` to keep it; `alpha = ...` returns to a held incidence.
"""
function set_inverse_alpha!(m::FullInverse; alpha = nothing, cl = nothing)
    (alpha === nothing) == (cl === nothing) && throw(ArgumentError("give alpha or cl"))
    if alpha === nothing
        m.hold_cl = true; m.cl = float(cl)
    else
        m.hold_cl = false; m.alpha = deg2rad(float(alpha))
    end
    return _mdes_qspcir!(m)
end

"""
    set_inverse_speed!(m, q; symmetric = false) -> m

Gives the session a new specified speed `q` at its `nc` points (the points of `m.s`), for its incidence (XFOIL's MODI and READ):
the mapping coefficients are recomputed from it. `q` must change sign once, at the stagnation point. With `symmetric = true`
the change is mirrored onto the other surface (XFOIL's symmetry flag). `m.q`, `m.cl`, `m.cm` then hold the speed of the new
coefficients, which is not exactly the given speed: no outline in a free stream of speed 1 has an arbitrary surface speed, and
`inverse_airfoil!` changes it once more when it restores the trailing-edge gap (in the validation cases the peak of a 4 to 5 %
local change of the speed kept 90 to 93 % of its size after this call and 70 to 81 % in the section that `inverse_airfoil!`
made; XFOIL does the same). Read `m.q` after `inverse_airfoil!` for the speed of the section that was made.
"""
function set_inverse_speed!(m::FullInverse, q::AbstractVector{<:Real}; symmetric::Bool = false)
    length(q) == m.nc || throw(ArgumentError("the speed must have the session's $(m.nc) points"))
    count(ic -> (q[ic] < 0) != (q[ic + 1] < 0), 1:(length(q) - 1)) == 1 || throw(ArgumentError("the speed must change sign exactly once (the stagnation point)"))
    _mdes_cncalc!(m, Float64.(q), symmetric)
    return _mdes_qspcir!(m)
end

"""
    filter_inverse_speed!(m; passes = 1) -> m

Smooths the specified speed by damping the high mapping coefficients (XFOIL's FILT: a Hanning filter to the power 0.2), `passes`
times.
"""
function filter_inverse_speed!(m::FullInverse; passes::Int = 1)
    for _ in 1:passes
        for k in 0:m.mc
            m.cn[k + 1] *= (0.5 * (1.0 + cos(pi * k / m.mc)))^0.2
        end
        _mdes_piqsum!(m)
    end
    return _mdes_qspcir!(m)
end

"""
    symmetric_inverse_speed!(m) -> m

Removes the camber part of the mapping (XFOIL's SYMM: the imaginary parts of the coefficients): the section becomes symmetric.
"""
function symmetric_inverse_speed!(m::FullInverse)
    for k in 1:m.mc
        m.cn[k + 1] = complex(real(m.cn[k + 1]), 0.0)
    end
    _mdes_piqsum!(m)
    return _mdes_qspcir!(m)
end

"""
    set_inverse_te!(m; gap = nothing, angle = nothing) -> m

The trailing-edge gap `(dx, dy)` (upper minus lower end point, in the section's units) and the trailing-edge angle in degrees
of the section that `inverse_airfoil!` will make (XFOIL's TGAP and TANG).
"""
function set_inverse_te!(m::FullInverse; gap = nothing, angle = nothing)
    gap === nothing || (m.dzte = complex(float(gap[1]), float(gap[2])))
    angle === nothing || (m.agte = float(angle) / 180.0)
    return m
end

"""
    perturb_inverse_coefficient!(m, n, dcn) -> m

Adds the complex number `dcn` to the mapping coefficient Cn, n from 1 (XFOIL's PERT): the coefficients are first reset from the
session's specified speed, then the one is changed and the trailing-edge gap restored.
"""
function perturb_inverse_coefficient!(m::FullInverse, n::Integer, dcn::Number)
    1 <= n <= m.mc || throw(ArgumentError("n must lie between 1 and $(m.mc)"))
    _mdes_cncalc!(m, m.q, false)
    _mdes_rotation_offset!(m)
    m.cn[n + 1] += complex(dcn)
    _mdes_geometry!(m)
    return _mdes_qspcir!(m)
end

"""
    inverse_airfoil!(m; name = m.name) -> Airfoil

The section of the session's present mapping coefficients (XFOIL's EXEC): `nc` points from the upper trailing edge round to the
lower, with the old chord, leading-edge position and trailing-edge gap. The session moves on to the new section (its `x`, `y`,
`s`, `q` are the new section's; `m.converged` tells whether the gap iteration met XFOIL's tolerance). Repanel the result
(`repanel_airfoil`) before a viscous analysis: the circle-plane points are sparse at the leading edge.
"""
function inverse_airfoil!(m::FullInverse; name::AbstractString = m.name)
    _mdes_rotation_offset!(m)
    _mdes_geometry!(m)
    af = Airfoil(String(name), real.(m.zc), imag.(m.zc))
    _mdes_qspcir!(m)
    return af
end
