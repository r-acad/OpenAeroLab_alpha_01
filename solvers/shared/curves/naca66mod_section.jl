# NACA 66(MOD) section generator for validation ladder tier 1c (14 September 2026).
#
# The Caltech GALCIT HSWT 1139/1142 hydrofoil (Shen 1982, DTNSRDC SPD-1049-01: t/c 0.09, f/c 0.020, 6-in chord) is a
# "NACA 66 (MOD)" of Brockett 1966 (DTMB Report 1780): the NACA 66-006 thickness form with the TMB-modified nose and
# tail, ordinates scaling linearly with the thickness ratio tau (twice the maximum half-thickness), and the NACA a = 0.8
# camber line normalised so that Y_C/f = 1 at mid-chord (f is the mid-chord camber), the thickness laid off
# PERPENDICULAR to the camber line. The thickness ordinates are read from the tracked transcription of Brockett's
# Tables 1 and 3 (memory/project_docs/_records/2026-09-14_tier1c_naca66mod/brockett1966_DTMB1780_table1_table3_NACA66mod_a08.csv) and
# interpolated by a clamped cubic spline in the angular variable theta = acos(1 - 2x) (the variable in which Brockett
# tabulates Table 1; near the nose Y_T/tau = sqrt(0.896 x) = 0.4733 theta, from rho_LE = 0.448 tau^2). The camber line
# is the analytic a = 0.8 mean line of Abbott and von Doenhoff, which reproduces Brockett's camber columns to 1e-4
# except three printed cells the record flags as typographical. Records: docs/2026-09-14_TIER1C_NACA66MOD_GEOMETRY.md.
#
# The tested model had the TMB finite trailing edge of 0.0666 tau = 0.006 c (0.9 mm on the 6-in model, inside its
# boundary layer at Re 2.6e6). `te=:sharp` removes that offset with a quadratic ramp from x0 (default mid-chord, where the
# TMB parabola of the aft thickness starts), so the ordinates forward of x0 are untouched and the trailing edge closes at
# (1, y_c(1)) = (1, 0): the section of every arm before October 2026. `te=:blunt` writes the section as tabulated, with
# its open edge. The channel C-grid meshes it only with a trailing-edge base (TOPO_MESH_TE_BASE > 0, the generator's
# construction CMeshGen.TE_BASE_CONSTRUCTION, 2 Oct 2026); with n_base = 0 the generator still refuses an open edge.
#
# Usage: julia --project=src --startup-file=no tools/naca66mod_section.jl [tau=0.09] [f=0.020] [N=150] [te=sharp] [x0=0.5] [out=tools/naca66mod_t09_f020_a08_sharp.dat]
# Output: the dual-surface format of tools/naca0012.dat (upper surface LE to TE, then lower surface LE to TE), chord 1,
# with provenance comments; read_airfoil_dat (src/cmesh/cmesh_gen.jl) accepts it.
module NACA66Mod

using LinearAlgebra
export brockett_tables, a08_camber, thickness_spline, section, write_dat, DEFAULT_TABLE
# (11 Dec 2026) the B-spline basis and the quadratic-programme solver, for the opt-in fair thickness law (thickness=:fair)
include(joinpath(@__DIR__, "spline_core.jl"))
include(joinpath(@__DIR__, "qp_ipm.jl"))

const DEFAULT_TABLE = normpath(joinpath(@__DIR__, "..", "memory", "project_docs", "_records", "2026-09-14_tier1c_naca66mod",
                                        "brockett1966_DTMB1780_table1_table3_NACA66mod_a08.csv"))
const TE_HALF = 0.0333          # Brockett's trailing-edge half-thickness, per unit tau
const LE_SLOPE_THETA = sqrt(0.896) / 2   # dY_T/(tau dtheta) at the nose: Y_T/tau = sqrt(2 rho_LE x)/tau, rho_LE = 0.448 tau^2

"Read the tracked transcription; returns (table1, table3) as named tuples of vectors (x, yt, yc, s)."
function brockett_tables(path::AbstractString=DEFAULT_TABLE)
    t1 = (x=Float64[], yt=Float64[], yc=Float64[], s=Float64[]); t3 = (x=Float64[], yt=Float64[], yc=Float64[], s=Float64[])
    for ln in eachline(path)
        s = strip(ln); (isempty(s) || startswith(s, "#") || startswith(s, "table")) && continue
        v = split(s, ','); length(v) == 5 || error("unexpected row: $s")
        t = parse(Int, v[1]); vals = [isempty(strip(c)) ? NaN : parse(Float64, c) for c in v[2:5]]   # Table 3 prints no slope at x = 0
        dst = t == 1 ? t1 : t == 3 ? t3 : error("unknown table $t")
        push!(dst.x, vals[1]); push!(dst.yt, vals[2]); push!(dst.yc, vals[3]); push!(dst.s, vals[4])
    end
    length(t1.x) == 19 && length(t3.x) == 27 || error("expected 19 + 27 stations, got $(length(t1.x)) + $(length(t3.x))")
    (t1, t3)
end

"""NACA a = 0.8 mean line (Abbott and von Doenhoff, section 4.7) per unit design lift coefficient: (y/c, dy/dx) at x."""
function a08_camber(x::Real; a::Real=0.8)
    0 <= x <= 1 || throw(ArgumentError("x must lie in [0, 1]"))
    g = -(1 / (1 - a)) * (a^2 * (0.5 * log(a) - 0.25) + 0.25)
    h = (1 / (1 - a)) * (0.5 * (1 - a)^2 * log(1 - a) - 0.25 * (1 - a)^2) + g
    ax = a - x; lax = ax == 0 ? 0.0 : log(abs(ax))
    lx = x == 0 ? 0.0 : log(x); l1 = x == 1 ? 0.0 : log(1 - x)        # the (1-x) ln(1-x) and x ln x terms vanish at the ends
    y = (1 / (2pi * (a + 1))) * ((1 / (1 - a)) * (0.5 * ax^2 * lax - 0.5 * (1 - x)^2 * l1 + 0.25 * (1 - x)^2 - 0.25 * ax^2) - x * lx + g - h * x)
    # the slope is finite at the trailing edge (-3.0025 per unit mid-chord camber) and logarithmically infinite at the nose
    dy = x == 0 ? Inf : (1 / (2pi * (a + 1))) * ((1 / (1 - a)) * ((1 - x) * l1 - ax * lax) - lx - 1 - h)
    (y, dy)
end
"Mid-chord camber of the a = 0.8 line per unit design lift (Brockett's normalisation Y_C/f = 1 at x = 0.5)."
a08_f_unit() = a08_camber(0.5)[1]

"""(11 Dec 2026, opt-in nose=:naca of `section`; the one airfoil parametrisation's world-class source.) The a = 0.8 mean line with the
NACA leading-edge convention (Abbott, von Doenhoff and Stivers, NACA Report 824, 1945; Abbott and von Doenhoff, Theory of Wing Sections,
section 6.4): the leading-edge radius is drawn with its centre on the line through the leading edge whose slope is the mean line's slope
at x = 0.005. Laying the thickness perpendicular to the a-series line itself, whose slope is logarithmically infinite at x = 0 (the
default nose=:perpendicular), twists the offsets at the tip: on the t/c 0.10, f/c 0.02 section the lower surface turns CONCAVE at
x of about 1e-5 (curvature -1441 per chord) and the tip's curvature is not 1/rho_LE. Here the mean line is replaced near the nose by that
polynomial m(x) = s0 x + b2 x^2 + ... + b6 x^6 on 0 <= x <= 0.005: its slope at the nose is s0 = dy/dx(0.005) (the convention's
radius-centre line), and its value and first four derivatives equal the a = 0.8 line's at x = 0.005, so the thickness offsets, laid
perpendicular to m, give a contour that is C3 there (curvature and its arc-length derivative continuous) and unchanged aft of 0.005 (the
tabulated region). The nose is then the thickness form's own: radius rho_LE = 0.448 tau^2 with its centre on the convention's line.
(The polynomial is this generator's choice; the convention fixes only the radius and its centre line. A first try, a C2 blend in log x
over 0.0025-0.01, put a curvature spike of 294 per chord on the lower surface at x 0.0032 and was replaced the same morning.)
Returns (y, dy/dx) per unit design lift coefficient, as a08_camber."""
function naca_nose_camber(x::Real; a::Real=0.8, x5::Real=0.005)
    x >= x5 && return a08_camber(x; a)
    b, s0 = naca_nose_poly(a, x5)
    (s0 * x + sum(b[k-1] * x^k for k in 2:6), s0 + sum(k * b[k-1] * x^(k - 1) for k in 2:6))
end
"The a = 0.8 line's value and first four derivatives at x (per unit design lift; analytic, valid for 0 < x < a)."
function a08_derivs(x::Real; a::Real=0.8)
    K = 1 / (2pi * (a + 1)); y, d1 = a08_camber(x; a)
    d2 = K * ((log(a - x) - log(1 - x)) / (1 - a) - 1 / x)
    d3 = K * ((-1 / (a - x) + 1 / (1 - x)) / (1 - a) + 1 / x^2)
    d4 = K * ((-1 / (a - x)^2 + 1 / (1 - x)^2) / (1 - a) - 2 / x^3)
    (y, d1, d2, d3, d4)
end
"Coefficients b2..b6 of the nose polynomial and its nose slope s0 (see naca_nose_camber)."
function naca_nose_poly(a::Real, x5::Real)
    t = a08_derivs(x5; a); s0 = t[2]
    M = zeros(5, 5); r = zeros(5)
    for d in 0:4, k in 2:6                                                       # d-th derivative of x^k at x5
        M[d+1, k-1] = d <= k ? prod(k-d+1:k; init=1) * x5^(k - d) : 0.0
    end
    r .= [t[1] - s0 * x5, t[2] - s0, t[3], t[4], t[5]]                          # the linear term's share removed
    (M \ r, s0)
end

# clamped cubic spline through (t, y) with end slopes s0, s1; returns a callable
struct Spline; t::Vector{Float64}; y::Vector{Float64}; m::Vector{Float64}; end
function clamped_spline(t::AbstractVector, y::AbstractVector, s0::Real, s1::Real)
    n = length(t); n == length(y) && n >= 3 || error("spline needs 3 points")
    issorted(t) && all(diff(t) .> 0) || error("spline abscissae must increase")
    h = diff(t)
    A = zeros(n, n); r = zeros(n)
    A[1, 1] = 2h[1]; A[1, 2] = h[1]; r[1] = 6 * ((y[2] - y[1]) / h[1] - s0)
    for i in 2:n-1
        A[i, i-1] = h[i-1]; A[i, i] = 2 * (h[i-1] + h[i]); A[i, i+1] = h[i]
        r[i] = 6 * ((y[i+1] - y[i]) / h[i] - (y[i] - y[i-1]) / h[i-1])
    end
    A[n, n-1] = h[n-1]; A[n, n] = 2h[n-1]; r[n] = 6 * (s1 - (y[n] - y[n-1]) / h[n-1])
    Spline(collect(Float64, t), collect(Float64, y), A \ r)
end
function (sp::Spline)(tq::Real)
    t, y, m = sp.t, sp.y, sp.m; n = length(t)
    tq <= t[1] && return y[1] + (tq - t[1]) * ((y[2] - y[1]) / (t[2] - t[1]) - (t[2] - t[1]) * (2m[1] + m[2]) / 6)
    tq >= t[n] && return y[n]
    i = searchsortedlast(t, tq); i = clamp(i, 1, n - 1)
    h = t[i+1] - t[i]; A = (t[i+1] - tq) / h; B = (tq - t[i]) / h
    A * y[i] + B * y[i+1] + ((A^3 - A) * m[i] + (B^3 - B) * m[i+1]) * h^2 / 6
end

"""Thickness ordinate Y_T/tau as a function of x: clamped cubic spline in theta = acos(1 - 2x) through the merged
stations of Brockett's Tables 1 and 3 (41 knots), nose slope sqrt(0.896)/2 per radian, zero slope at the tail."""
function thickness_spline(tables=brockett_tables())
    t1, t3 = tables
    pts = Dict{Float64,Float64}()
    for (xs, ys) in ((t1.x, t1.yt), (t3.x, t3.yt)), (x, y) in zip(xs, ys)
        k = round(x; digits=9)
        haskey(pts, k) && abs(pts[k] - y) > 1e-12 && error("tables disagree at x=$k: $(pts[k]) vs $y")
        pts[k] = y
    end
    xs = sort!(collect(keys(pts))); ys = [pts[x] for x in xs]
    th = acos.(clamp.(1 .- 2 .* xs, -1, 1))
    sp = clamped_spline(th, ys, LE_SLOPE_THETA, 0.0)
    x -> sp(acos(clamp(1 - 2x, -1, 1)))
end

"""(11 Dec 2026, opt-in thickness=:fair of `section`.) The fair thickness law: Y_T/tau as a clamped B-spline of degree p in
theta = acos(1 - 2x) on `nspan` uniform spans of [0, pi], the one of least third-derivative energy int (d^3 Y/dtheta^3)^2 dtheta among
those that
  - pass within `delta` of each of Brockett's 41 merged stations (default 5e-5, half a unit of the printed fourth decimal: the table's own
    precision, 5e-6 chord at t/c 0.10), the stations aft of x0 first reduced by the sharp-edge ramp when te = :sharp;
  - are odd at the nose: Y = 0, dY/dtheta = sqrt(0.896)/2 exactly (rho_LE = 0.448 tau^2), d2Y = d4Y = 0, so that the thickness form is
    smooth through the leading edge (the clamped cubic of thickness_spline has d2Y != 0 there: a curvature jump at the tip);
  - are even at the tail: dY = d3Y = d5Y = 0 at theta = pi (so Y is analytic in 1 - x; the clamped cubic's d3Y != 0 gave a
    (1 - x)^(-1/2) trailing-edge curvature), Y = 0 for te = :sharp, Brockett's 0.0333 for te = :blunt.
The interpolating cubic follows the table's rounding: at the two stations 0.0075 and 0.007596 (Tables 3 and 1, 1e-4 apart) a rounding
of 5e-5 is a 20% slope error, seen as curvature spikes on the contour. Solved as a quadratic programme (qp_ipm.jl). Returns
(Y_T/tau as a function of x, report)."""
function thickness_fair(tables=brockett_tables(); te::Symbol=:blunt, x0::Real=0.5, nspan::Integer=64, p::Integer=5, delta::Real=5e-5)
    te in (:sharp, :blunt) || error("te must be :sharp or :blunt")
    t1, t3 = tables; pts = Dict{Float64,Float64}()
    for (xs, ys) in ((t1.x, t1.yt), (t3.x, t3.yt)), (x, y) in zip(xs, ys)
        k = round(x; digits=9); haskey(pts, k) && abs(pts[k] - y) > 1e-12 && error("tables disagree at x=$k"); pts[k] = y
    end
    xs = sort!(collect(keys(pts))); ys = [pts[x] for x in xs]
    ramp(x) = te == :sharp && x > x0 ? TE_HALF * ((x - x0) / (1 - x0))^2 : 0.0
    tgt = ys .- ramp.(xs); th = acos.(clamp.(1 .- 2 .* xs, -1, 1))
    U = vcat(zeros(p + 1), collect(range(0.0, pi; length=nspan + 1))[2:end-1], fill(Float64(pi), p + 1)); n = length(U) - p - 1
    function row(u, d)
        D, k = basis_ders(U, p, n, u, d); r = zeros(n)
        for j in 0:p; r[k-p+j] = D[d+1, j+1]; end
        r
    end
    yend = te == :sharp ? 0.0 : TE_HALF
    eq = [(0.0, 0, 0.0), (0.0, 1, LE_SLOPE_THETA), (0.0, 2, 0.0), (0.0, 4, 0.0), (Float64(pi), 0, yend), (Float64(pi), 1, 0.0), (Float64(pi), 3, 0.0), (Float64(pi), 5, 0.0)]
    Aeq = vcat([row(u, d)' for (u, d, _) in eq]...); beq = [v for (_, _, v) in eq]
    inner = findall(i -> 0 < xs[i] < 1, eachindex(xs))
    B = vcat([row(th[i], 0)' for i in inner]...)
    A = vcat(B, -B); b = vcat(tgt[inner] .+ delta, -(tgt[inner] .- delta))
    G = deriv_gram(U, p, 3); H = 2 .* G ./ maximum(abs, G)
    c, r = qp_ipm(H, zeros(n), A, b; Aeq, beq, tol=1e-11, maxit=120, stop=:kkt)   # (11 Dec 2026, review finding 4: the component-wise first-order stop)
    r.converged || @warn "thickness_fair: the quadratic programme reports merit $(r.merit) after $(r.iterations) iterations"
    function Y(x)
        u = acos(clamp(1 - 2x, -1, 1)); D, k = basis_ders(U, p, n, u, 0)
        sum(D[1, j+1] * c[k-p+j] for j in 0:p)
    end
    dev = [Y(xs[i]) - tgt[i] for i in eachindex(xs)]
    Y, (; converged=r.converged, merit=r.merit, iterations=r.iterations, max_dev=maximum(abs, dev), active=count(abs.(dev[inner]) .> 0.999delta),
        nstations=length(xs), U, c, p, delta, energy=dot(c, G * c))
end

"""(11 Dec 2026) The NACA leading-edge circle of the section (Report 824 convention): radius rho_LE = 0.448 tau^2, centre on the line
through the leading edge (0, 0) whose slope is the mean line's at x = 0.005. Returns (xc, yc, rho, theta5)."""
function le_circle(tau::Real, f::Real)
    cli = f / a08_f_unit(); th5 = atan(cli * a08_camber(0.005)[2]); rho = 0.448 * tau^2
    (rho * cos(th5), rho * sin(th5), rho, th5)
end

"""Section of thickness ratio tau and mid-chord camber ratio f: upper and lower surfaces from the leading edge to the
trailing edge at N+1 cosine-spaced stations each; te = :sharp removes the TMB trailing-edge offset with a quadratic
ramp from x0, :blunt keeps it. Returns (xu, yu, xl, yl, info)."""
function section(tau::Real=0.09, f::Real=0.020; N::Integer=150, te::Symbol=:sharp, x0::Real=0.5, tables=brockett_tables(), nose::Symbol=:perpendicular,
                 thickness::Symbol=:spline)
    te in (:sharp, :blunt) || error("te must be :sharp or :blunt")
    nose in (:perpendicular, :naca) || error("nose must be :perpendicular or :naca")
    thickness in (:spline, :fair) || error("thickness must be :spline or :fair")
    fairlaw = thickness === :fair                                               # the fair law already holds the sharp-edge ramp
    yt_unit = fairlaw ? thickness_fair(tables; te, x0)[1] : thickness_spline(tables); funit = a08_f_unit(); cli = f / funit
    ramp_on = te == :sharp && !fairlaw
    xs = [(1 - cos(pi * i / N)) / 2 for i in 0:N]
    xu = zeros(N + 1); yu = zeros(N + 1); xl = zeros(N + 1); yl = zeros(N + 1)
    for (k, x) in enumerate(xs)
        yt = tau * yt_unit(x)
        ramp_on && x > x0 && (yt -= tau * TE_HALF * ((x - x0) / (1 - x0))^2)
        yc, dyc = nose === :naca ? naca_nose_camber(x) : a08_camber(x); yc *= cli; dyc *= cli
        th = isfinite(dyc) ? atan(dyc) : (dyc > 0 ? pi / 2 : -pi / 2)
        xu[k] = x - yt * sin(th); yu[k] = yc + yt * cos(th)
        xl[k] = x + yt * sin(th); yl[k] = yc - yt * cos(th)
    end
    xu[1] = xl[1] = 0.0; yu[1] = yl[1] = 0.0                                   # the nose point
    te == :sharp && (yu[end] = yl[end] = 0.0; xu[end] = xl[end] = 1.0)          # closed tail at (1, 0)
    # diagnostics: maximum thickness and its station from the thickness law (perpendicular offsets aside)
    xx = range(0, 1; length=2001); tt = [2tau * yt_unit(x) - (ramp_on && x > x0 ? 2tau * TE_HALF * ((x - x0) / (1 - x0))^2 : 0.0) for x in xx]
    imax = argmax(tt)
    info = (tau=Float64(tau), f=Float64(f), cli=cli, f_unit=funit, te=te, x0=Float64(x0), N=Int(N), thickness=thickness, nose=nose,
            t_max=tt[imax], x_tmax=xx[imax], te_gap=abs(yu[end] - yl[end]), rho_le=0.448 * tau^2,
            zero_lift_thin_airfoil_deg=rad2deg(cli * thin_airfoil_alpha0_per_cli()))
    (xu, yu, xl, yl, info)
end

# thin-airfoil zero-lift angle of the a = 0.8 line per unit c_li (radians): alpha_0 = (1/pi) int_0^pi (dy/dx)(1 - cos t) dt with x = (1 - cos t)/2 (negative for positive camber)
function thin_airfoil_alpha0_per_cli(; n::Integer=20000)
    s = 0.0
    for i in 1:n
        t = (i - 0.5) * pi / n; x = (1 - cos(t)) / 2
        s += a08_camber(x)[2] * (1 - cos(t))
    end
    s * (pi / n) / pi
end

"Write the dual-surface coordinate file (upper LE to TE, then lower LE to TE) with provenance comments."
function write_dat(path::AbstractString, xu, yu, xl, yl, info)
    open(path, "w") do io
        println(io, "# NACA 66(MOD): Brockett 1966 (DTMB 1780) TMB-modified NACA 66 thickness form, tau=", info.tau,
                ", with the NACA a=0.8 camber line, f/c=", info.f, " (mid-chord; c_li=", round(info.cli; digits=5), ")")
        println(io, "# Generated by tools/naca66mod_section.jl from memory/project_docs/_records/2026-09-14_tier1c_naca66mod/brockett1966_DTMB1780_table1_table3_NACA66mod_a08.csv;")
        println(io, "# thickness perpendicular to the camber line; trailing edge ", info.te == :sharp ?
                "closed sharply (TMB offset 0.0333 tau removed by a quadratic ramp from x=$(info.x0))" : "blunt as tabulated (half-thickness 0.0333 tau)",
                "; N=", info.N, " cosine stations per surface.")
        println(io, "# Section of the Caltech HSWT 1139/1142 hydrofoil (Shen 1982, DTNSRDC SPD-1049-01: t/c 0.09, f/c 0.020); records docs/2026-09-14_TIER1C_NACA66MOD_GEOMETRY.md.")
        println(io, "# Format as tools/naca0012.dat: upper surface LE->TE, then lower surface LE->TE, chord 1.")
        for (x, y) in zip(xu, yu); println(io, lpad(string(round(x; digits=7)), 10), " ", lpad(string(round(y; digits=7)), 11)); end
        for (x, y) in zip(xl, yl); println(io, lpad(string(round(x; digits=7)), 10), " ", lpad(string(round(y; digits=7)), 11)); end
    end
    path
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    using .NACA66Mod
    arg(i, d) = length(ARGS) >= i ? ARGS[i] : d
    tau = parse(Float64, arg(1, "0.09")); f = parse(Float64, arg(2, "0.020")); N = parse(Int, arg(3, "150"))
    te = Symbol(arg(4, "sharp")); x0 = parse(Float64, arg(5, "0.5"))
    out = arg(6, joinpath(@__DIR__, "naca66mod_t09_f020_a08_sharp.dat"))
    xu, yu, xl, yl, info = section(tau, f; N=N, te=te, x0=x0)
    write_dat(out, xu, yu, xl, yl, info)
    println("NACA66MOD SECTION: tau=", info.tau, " f=", info.f, " c_li=", round(info.cli; digits=5), " te=", info.te, " x0=", info.x0,
            " t_max=", round(info.t_max; digits=5), " at x=", round(info.x_tmax; digits=4), " te_gap=", round(info.te_gap; digits=6),
            " rho_LE=", round(info.rho_le; digits=6), " thin-airfoil zero-lift=", round(info.zero_lift_thin_airfoil_deg; digits=3), " deg -> ", out)
end
