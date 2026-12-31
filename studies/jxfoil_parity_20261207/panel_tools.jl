# NACA 5-digit sections and repanelling (7 Dec 2026): XFOIL's NACA5 (naca.f) and its PANE / PPAR commands (PANGEN), as public
# functions. The 4-digit generator `xfoil_naca4_airfoil` and the panelling routine `_xfoil_pangen` (inviscid_solver.jl) were
# already here; this file adds the 5-digit family and a public door to the panelling for any section.

# XFOIL's table (naca.f): first three digits -> (m, c) of the camber line; design lift 0.3, camber maximum at 0.05 ... 0.25 c.
const _NACA5_TABLE = ((210, 0.0580, 361.4), (220, 0.1260, 51.64), (230, 0.2025, 15.957), (240, 0.2900, 6.643), (250, 0.3910, 3.230))

"""
    _xfoil_naca5_buffer(code; nside = 120) -> (xb, yb)

XFOIL's NACA5 buffer airfoil (naca.f), in single precision as XFOIL computes it: trailing edge -> upper surface -> nose -> lower
surface -> trailing edge, 2 nside - 1 points. As in XFOIL the thickness is added along y (not normal to the camber line).
"""
function _xfoil_naca5_buffer(code::Integer; nside::Int = 120)
    10000 <= code <= 99999 || throw(ArgumentError("a NACA 5-digit designation has five digits (got $code)"))
    T = Float32
    n543 = code ÷ 100; k = findfirst(r -> r[1] == n543, _NACA5_TABLE)
    k === nothing && throw(ArgumentError("NACA $code: the first three digits must be 210, 220, 230, 240 or 250 (XFOIL's set)"))
    m = T(_NACA5_TABLE[k][2]); c = T(_NACA5_TABLE[k][3]); t = T(code % 100) / T(100)
    an = T(1.5); anp = an + one(T)
    xx = Vector{T}(undef, nside); yt = Vector{T}(undef, nside); yc = Vector{T}(undef, nside)
    for i in 1:nside
        frac = T(i - 1) / T(nside - 1)
        xx[i] = i == nside ? one(T) : one(T) - anp * frac * (one(T) - frac)^an - (one(T) - frac)^anp
        x = xx[i]
        yt[i] = (T(0.29690) * sqrt(max(x, zero(T))) - T(0.12600) * x - T(0.35160) * x^2 + T(0.28430) * x^3 - T(0.10150) * x^4) * t / T(0.20)
        yc[i] = x < m ? (c / T(6)) * (x^3 - T(3) * m * x^2 + m * m * (T(3) - m) * x) : (c / T(6)) * m^3 * (one(T) - x)
    end
    nb = 2 * nside - 1; xb = Vector{T}(undef, nb); yb = Vector{T}(undef, nb); ib = 0
    for i in nside:-1:1; ib += 1; xb[ib] = xx[i]; yb[ib] = yc[i] + yt[i]; end
    for i in 2:nside; ib += 1; xb[ib] = xx[i]; yb[ib] = yc[i] - yt[i]; end
    return Float64.(xb), Float64.(yb)
end

"""
    xfoil_naca5_airfoil(code; npan = 160) -> Airfoil

A NACA 5-digit section by XFOIL's own route: its `NACA 23012` command (the NACA5 buffer, then the panelling). The first three
digits must be 210, 220, 230, 240 or 250, as in XFOIL; the last two are the thickness in percent. XFOIL adds the thickness along
y, so the outline differs slightly from the textbook construction normal to the camber line.
"""
function xfoil_naca5_airfoil(code::Integer; npan::Int = 160)
    xb, yb = _xfoil_naca5_buffer(code; nside = 120)
    return _xfoil_pangen(xb, yb; params = XFoilPanelingParams(npan = npan), name = "NACA$(code)")
end

"""
    repanel_airfoil(af; npan = 160, cvpar = 1.0, cterat = 0.15, ctrrat = 0.2,
                    xsref1 = 1.0, xsref2 = 1.0, xpref1 = 1.0, xpref2 = 1.0, name = af.name) -> Airfoil

A new set of `npan` points on the outline of `af`, placed by XFOIL's panelling (its PANE command with the PPAR settings): bunched
by curvature (`cvpar`), with the trailing-edge to leading-edge spacing ratio `cterat`, the refined-area ratio `ctrrat` and the
refinement limits on the upper (`xsref1`, `xsref2`) and lower (`xpref1`, `xpref2`) surfaces. The defaults are XFOIL's. The points
lie on the spline through the points of `af`. Plain numbers only (the panelling iterates in Float64).
"""
function repanel_airfoil(af::Airfoil; npan::Int = 160, cvpar::Real = 1.0, cterat::Real = 0.15, ctrrat::Real = 0.2,
                         xsref1::Real = 1.0, xsref2::Real = 1.0, xpref1::Real = 1.0, xpref2::Real = 1.0, name::AbstractString = af.name)
    params = XFoilPanelingParams(npan = npan, cvpar = cvpar, cterat = cterat, ctrrat = ctrrat, xsref1 = xsref1, xsref2 = xsref2, xpref1 = xpref1, xpref2 = xpref2)
    return _xfoil_pangen(Float64.(af.x), Float64.(af.y); params = params, name = String(name))
end
