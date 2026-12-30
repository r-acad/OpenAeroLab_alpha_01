# =====================================================================================================================
# transition.jl -- WHERE THE SST BOUNDARY LAYER TURNS TURBULENT (24 Dec 2026; opt-in, PB_SST_LAMINAR and PB_SST_NCRIT).
#
# The layer is laminar from the stagnation point to a station on each side: there k has no production and mu_t is 0, and k's skewness correction is
# bounded as omega's is (assemble_komega.jl). The stations are
#   * given (sst_laminar = (upper, lower), chords behind the nose), or
#   * predicted from the solution's own surface pressure while the steady mode marches (sst_ncrit > 0): the e^N method, as in XFOIL. The laminar layer
#     is marched from the stagnation point with the edge speed sqrt(1 - Cp) by the momentum and kinetic-energy integral equations with XFOIL's laminar
#     closure (Drela and Giles 1987; third_party/JXfoil/src/viscous_closure.jl), and N, the growth of the most amplified Tollmien-Schlichting wave, is
#     integrated along it. The station is where N = sst_ncrit, TRANSITION_XMAX chords at most. A layer that separates before stays laminar for a short
#     way, in which it lifts off the wall and N grows on (behind_separation); the station then has the cause `separation`, and the record keeps the
#     separation point. Predicting it here and not in a panel code makes it consistent with the flow it is used in and keeps Gurney flaps possible.
#     The pressure alone does not show every separation: over a long bubble it is nearly constant, and a layer marched on it stays attached to the bubble's
#     end; a station can then stand inside the bubble and the flow finds no rest. With sst_ncrit_friction the layer has also separated where the flow's own wall
#     friction turns backwards ahead of the station: from the start (:on), or once the stations have used up their moves far from their readings and the march no
#     longer gets on (:auto, the default). A coarse start that ends with a station so far off tries the same and keeps it only where it ends better (tr_trial). A run
#     that does not come to either is the same to the last bit (30 Dec 2026).
# sst_ncrit stands for the disturbances of the stream: 9 is XFOIL's default; measured transition of the NLF(1)-0416 (NASA TP-1861, Re 1e6 to 4e6) and of
# the NACA 0012 (ARC R&M 3726) is matched to about 0.01 chord by 5 to 6.
#
# Everything here is host arithmetic on the wall faces of one section (a few hundred), once in several steps. In 3D the same march applies along each
# strip of the wing (no crossflow instability).
# =====================================================================================================================
const TRANSITION_XMAX = 0.9
const TRANSITION_MOVES = 12        # most moves of the stations while the flow forms
const TRANSITION_TRIES = 20        # and after converged readings
const TRANSITION_FIRST = 2e-2      # longest first move after the friction has been taken up, chords
const TRANSITION_FAR = 1e-2        # farther than this from its reading a station is not settled, chords

"""
One side's station: where its laminar layer ends, as an arc length. `s` in use, `r` the last reading and `how` it ended the layer (:amplification, :separation,
:limit or :given), `sep` where the attached layer ended at that reading. While the flow forms: `longest` the longest next move, `last` the last one, `same` the moves in its direction before it, `rest` true when it
stays. From converged flows: `a` and `b` the last stations whose readings lay above and below them, `ga` and `gb` by how much, `tries` their number.
"""
mutable struct Station
    s::Float64; r::Float64; how::Symbol
    longest::Float64; last::Float64; same::Int; rest::Bool
    a::Float64; b::Float64; ga::Float64; gb::Float64; oa::Float64; ob::Float64; tries::Int
    sep::Float64
end
Station(s::Real) = Station(s, s, :given, Inf, 0.0, 0, true, -Inf, Inf, 0.0, 0.0, 0.0, 0.0, 0, s)
"""
The wall faces in order from the lower trailing edge round the nose to the upper one, S the arc length at their edges and x the chord fraction there;
the laminar part lies between S = lo.s and S = up.s. `cells`, `col`: the cells within laminar_depth of the wall and each one's face.
"""
mutable struct Transition
    ncrit::Float64
    faces::Vector{Int}
    S::Vector{Float64}
    x::Vector{Float64}
    cells::Vector{Int}
    col::Vector{Int}
    at::Vector{Int}                  # each face's place in the mesh's list of wall faces, and the wall's direction there, of increasing S
    tx::Vector{Float64}
    ty::Vector{Float64}
    up::Station; lo::Station
    moves::Int
    exact::Bool                      # the flow has met its tolerances once: from there on only converged readings count
    handed::Bool                     # the stations come from the coarsened mesh
    friction::Bool                   # a layer has also separated where the wall friction turns (sst_ncrit_friction)
    auto::Bool                       # that is taken up only when the stations find no rest without it
    back::Int                        # the march came to no rest after the stations had moved on (out of steps or time, or no progress): the step of the converged flow that the end rests on (SteadyOptions.tr_rest, tr_wait); 0: no such end
end

"Depth of the laminar part from the wall, chords: more than the layer ahead of transition, which grows as Re^-1/2 (0.053 at Re 1e4, 0.016 at 1e5: JXfoil)."
laminar_depth(cfg) = max(0.02, 8*sqrt(cfg.mu/cfg.rho_l))

_interp1(xs, ys, q) = (i = clamp(searchsortedlast(xs, q), 1, length(xs) - 1); ys[i] + (ys[i+1] - ys[i])*clamp((q - xs[i])/(xs[i+1] - xs[i]), 0.0, 1.0))
"The arc length of the point x chords behind the nose on the upper (side = 1) or lower side."
function station_of(t::Transition, x::Real, side::Integer)
    n = argmin(t.x); r = side > 0 ? (n:length(t.x)) : (n:-1:1)
    for (p, q) in zip(r, Iterators.drop(r, 1))
        t.x[q] >= x > t.x[p] && return t.S[p] + (t.S[q] - t.S[p])*(x - t.x[p])/(t.x[q] - t.x[p])
    end
    x <= t.x[n] ? t.S[n] : t.S[last(r)]
end
"The stations in use, chords behind the nose: (upper, lower)."
transition_stations(t::Transition) = (_interp1(t.S, t.x, t.up.s), _interp1(t.S, t.x, t.lo.s))
transition_reading(t::Transition) = (_interp1(t.S, t.x, t.up.r), _interp1(t.S, t.x, t.lo.r))

"The laminar part of cfg on this mesh; nothing without one (sst_laminar = (0, 0) and sst_ncrit = 0)."
function transition_work(m::PBMesh, cfg, wdist)
    xu, xl = cfg.sst_laminar; xu == 0 && xl == 0 && cfg.sst_ncrit == 0 && return nothing
    m.family === :cmesh && !is_hybrid(m) || throw(ArgumentError("PBConfig.sst_laminar and sst_ncrit need a C-mesh of one section"))
    f = Int.(_host(m.foil)); isempty(f) && throw(ArgumentError("PBConfig.sst_laminar and sst_ncrit need an airfoil"))
    ci = _host(m.ci); own = _host(m.bown); col = Int.(ci[own[f]]); p = sortperm(col); f = f[p]; col = col[p]      # p: the faces' places in the mesh's list
    xn = _host(m.xn); yn = _host(m.yn); a = _host(m.bna)[f]; b = _host(m.bnb)[f]
    b[1] == a[2] || ((a, b) = (b, a))                                             # each face from the end it shares with the face before it
    all(b[k] == a[k+1] for k in 1:length(f)-1) || throw(ArgumentError("the airfoil's wall faces do not form one line"))
    X = vcat(xn[a], xn[b[end]]); Y = vcat(yn[a], yn[b[end]]); n = argmin(X)
    if sum(Y[1:n])/n > sum(Y[n:end])/(length(Y) - n + 1); reverse!(X); reverse!(Y); reverse!(f); reverse!(col); reverse!(p); n = argmin(X); end
    S = vcat(0.0, cumsum(hypot.(diff(X), diff(Y)))); ds = diff(S); lo, hi = extrema(X); at = Dict(col[k] => k for k in eachindex(col))
    blk = _host(m.cblk); d = _host(wdist); lim = laminar_depth(cfg)*(hi - lo)
    cells = [c for c in 1:m.nc if blk[c] == 0x00 && d[c] < lim && haskey(at, Int(ci[c]))]
    t = Transition(cfg.sst_ncrit, f, S, (X .- lo) ./ (hi - lo), cells, [at[Int(ci[c])] for c in cells], p, diff(X) ./ ds, diff(Y) ./ ds, Station(S[n]), Station(S[n]), 0, false, false, cfg.sst_ncrit_friction === :on, cfg.sst_ncrit_friction === :auto, 0)
    cfg.sst_ncrit == 0 ? (t.up = Station(station_of(t, xu, 1)); t.lo = Station(station_of(t, xl, -1))) : restart_transition!(t, S[n], S[n])
    t
end
"Per cell the turbulent share: 0 in the laminar part, 1 outside it, the uncovered share of the face in the two columns that hold a station."
function laminar_field(t::Transition, nc::Integer)
    v = ones(nc)
    for (c, k) in zip(t.cells, t.col)
        v[c] = 1 - clamp((min(t.S[k+1], t.up.s) - max(t.S[k], t.lo.s))/(t.S[k+1] - t.S[k]), 0.0, 1.0)
    end
    v
end

# ---- the laminar layer on a given edge speed (incompressible; lengths in chords, speeds in U, nu = 1/Re) ----------------------------------------------
_lam_hs(h) = h < 4.35 ? (q = h - 4.35; 0.0111*q^2/(h + 1) - 0.0278*q^3/(h + 1) + 1.528 - 0.0002*(q*h)^2) : 0.015*(h - 4.35)^2/h + 1.528
_lam_cf(h) = 0.5*(h < 5.5 ? 0.0727*(5.5 - h)^3/(h + 1) - 0.07 : 0.015*(1 - 1/(h - 4.5))^2 - 0.07)          # Re_theta Cf/2
_lam_di(h) = h < 4 ? 0.00205*(4 - h)^5.5 + 0.207 : (q = h - 4; -0.0016*q^2/(1 + 0.02*q^2) + 0.207)          # Re_theta 2 C_D/H*
"The shape factor at zero wall friction in this closure (3.831): the profile of a layer that has just separated."
const LAM_HS = let a = 3.0, b = 5.0; for _ in 1:60; c = (a + b)/2; _lam_cf(c) > 0 ? (a = c) : (b = c); end; a; end
"The parts a step of the march is cut into, one after the other until it can be done."
const LAM_PARTS = (16, 64, 256)
"dN/ds of the envelope (XFOIL's DAMPL)."
function _amplification(h, th, rt)
    q = 1/(h - 1); crit = 2.492*q^0.43 + 0.7*(tanh(14q - 9.24) + 1); g = log10(rt); g < crit - 0.08 && return 0.0
    r = clamp((g - crit + 0.08)/0.16, 0.0, 1.0)
    max((-0.05 + 2.7q - 5.5q^2 + 3q^3)*(0.028*(h - 1) - 0.0345*exp(-(3.87q - 2.52)^2))/th, 0.0)*(3r^2 - 2r^3)
end
"""
The angle at which a separated layer leaves the wall, as its tangent times Re_theta at separation: van Ingen's mean of measurements (1980), quoted by Dini and Maughmer (NASA
grant NAG-1-778, 1990, eq. 3.19). They preferred a value that follows the pressure gradient, 2 to 30 for their bubbles; the reading changes little over that range (NACA 0012,
Re 1e6, 11 degrees: 0.021 to 0.019).
"""
const SEPARATION_ANGLE = 17.5
"The shape factor of the fastest growth: beyond it the rate is kept."
const LAM_HM = let h = LAM_HS:0.01:30.0; h[argmax([_amplification(x, 1.0, 1e4) for x in h])]; end
"""
    behind_separation(x, N, th, rt, ncrit, last) -> place

Where the waves of a layer that separates at x with N, the thickness th and Re_theta rt reach ncrit, `last` at most. The layer leaves the wall at a constant
angle and is taken to keep its momentum thickness; the still air below it adds to the displacement thickness, so H grows evenly from its value at zero friction, and the
waves grow at the envelope's rate for that H.
"""
function behind_separation(x, N, th, rt, ncrit, last)
    N >= ncrit && return min(x, last)
    slope = SEPARATION_ANGLE/(rt*th); h = LAM_HS; g = _amplification(h, th, rt)
    while h < LAM_HM && x < last
        h2 = min(h + 0.05, LAM_HM); ds = (h2 - h)/slope; g2 = _amplification(h2, th, rt); M = N + 0.5*(g + g2)*ds
        M >= ncrit && (n = ncrit - N; return min(x + 2n/(g + sqrt(g^2 + 2n*(g2 - g)/ds)), last))      # the rate changes evenly over the step
        x += ds; N = M; h = h2; g = g2
    end
    g > 0 ? min(x + (ncrit - N)/g, last) : last
end
"""
    laminar_end(s, ue, re, ncrit) -> (s_end, how, N, s_attached)

March the laminar layer along s (from the stagnation point, increasing) with the edge speed ue: where it turns turbulent, by :amplification (N = ncrit) or
:separation (zero friction), or :limit at the last station; N where the attached layer ends, and that place. A separated layer is laminar for a short way, in which the waves
grow on until N = ncrit (behind_separation). Without that way the point would jump by some hundredths of the chord where the cause changes, and lie in front of the
measured one. Stagnation flow (theta^2 = 0.075 nu/(due/ds), H = 2.216) up to ue = 0.03.
"""
laminar_end(s::AbstractVector, ue::AbstractVector, re::Real, ncrit::Real) = _laminar_march(s, ue, re, ncrit, s[end], false)
"""
The same for a layer that is known to separate at `sep`, if these equations keep it attached that far (sep = Inf: nothing is known); the earlier end of the two. Close behind
the nose the layer that has left the wall can be too thin for any wave to grow, and would reach the last station where the attached one turns turbulent early.
"""
function laminar_end(s::AbstractVector, ue::AbstractVector, re::Real, ncrit::Real, sep::Real)
    p = laminar_end(s, ue, re, ncrit); i = findfirst(>=(sep), s); k = findfirst(>=(0.03), ue); (i === nothing || k === nothing || i <= k + 1) && return p
    q = _laminar_march(vcat(s[1:i-1], sep), vcat(ue[1:i-1], ue[i-1] + (ue[i] - ue[i-1])*(sep - s[i-1])/(s[i] - s[i-1])), re, ncrit, s[end], true); q[1] < p[1] ? q : p
end
"`last`: where a separated layer ends at most; `leaves`: the layer separates at the last station."
function _laminar_march(s::AbstractVector, ue::AbstractVector, re::Real, ncrit::Real, last::Real, leaves::Bool)
    n = length(s); k = findfirst(>=(0.03), ue); (k === nothing || k == n) && return (s[n], :limit, 0.0, s[n])
    ue = max.(ue, 1e-6)                                                            # a speed that falls to zero separates as one that falls to nearly zero
    th = sqrt(0.075*s[k]/(re*ue[k])); h = 2.216; N = 0.0
    "One trapezoidal step of the two equations from (th, h, ua) over ds to ub: (converged, theta, H)."
    function step(th, h, ua, ub, ds)
        R1 = re*ua*th; c1 = _lam_cf(h)/(R1*th); d1 = (_lam_di(h) - _lam_cf(h))/(R1*th); h1 = _lam_hs(h); L = log(ub/ua); t0 = log(th)
        function r(t, H)
            T = exp(t); R2 = re*ub*T; cf = _lam_cf(H)
            (t - t0 + (0.5*(h + H) + 2)*L - 0.5*ds*(c1 + cf/(R2*T)), log(_lam_hs(H)/h1) + (1 - 0.5*(h + H))*L - 0.5*ds*(d1 + (_lam_di(H) - cf)/(R2*T)))
        end
        t = t0; H = h
        for _ in 1:40
            r1, r2 = r(t, H); max(abs(r1), abs(r2)) < 1e-10 && return (true, exp(t), H)
            e = 1e-7; a1, a2 = r(t + e, H); b1, b2 = r(t, H + e); A = (a1 - r1)/e; B = (b1 - r1)/e; C = (a2 - r2)/e; D = (b2 - r2)/e; q = A*D - B*C
            (abs(q) > 1e-30 && isfinite(q)) || break
            dt = (B*r2 - D*r1)/q; dH = (C*r1 - A*r2)/q; f = min(1.0, 0.3/max(abs(dH), 1e-30), 0.5/max(abs(dt), 1e-30)); t += f*dt; H += f*dH
            (isfinite(t) && isfinite(H) && H > 1.02) || break
        end
        (false, th, h)
    end
    behind(x, M, T, u) = (behind_separation(x, M, T, re*u*T, ncrit, last), :separation, M, x)
    for i in k+1:n
        done = false; far = s[i-1]; Nf = N; Tf = th
        # a long step in parts, the edge speed linear between the stations. The layer follows its edge speed over the length ue theta^2/nu: at the nose of a
        # coarse mesh a face is many times that long, and one step across it gives a negative friction in an accelerating flow (review of 24 Dec 2026).
        # At separation the equations end inside a face: only the finest march tells where, and how far N has grown there. Taken from a coarser one, or as the centre of
        # the face before it, the prediction would stand still while the pressure changes and then move by up to a whole face (two reviews of 26 Dec 2026)
        for parts in LAM_PARTS
            T, H, M, ua, sq = th, h, N, ue[i-1], s[i-1]; ok = true
            while sq < s[i]
                ds = min(s[i] - s[i-1], 0.2*re*ua*T^2)/parts; sb = sq + ds < s[i] - 1e-3*ds ? sq + ds : s[i]; ds = sb - sq; ds > 0 || (ok = false; break)
                ub = sb == s[i] ? ue[i] : ue[i-1] + (ue[i] - ue[i-1])*(sb - s[i-1])/(s[i] - s[i-1]); ok, T2, H2 = step(T, H, ua, ub, ds); ok || break
                fa = _lam_cf(H); fb = _lam_cf(H2); fb <= 0 && (parts < LAM_PARTS[end] ? (ok = false; break) : return behind(sq + ds*(fa <= 0 ? 0.0 : fa/(fa - fb)), M, T, ua))
                a = _amplification(H, T, re*ua*T); b = _amplification(H2, T2, re*ub*T2); near = min(20*(ncrit - M), 20.0)
                M2 = M + ds*(sqrt(0.5*(a^2 + b^2)) + (near <= 0 ? 1.0 : exp(-near))*0.002/(T + T2))           # XFOIL's AXSET
                M2 >= ncrit && (x = sq + ds*(ncrit - M)/(M2 - M); return (x, :amplification, Float64(ncrit), x))
                T, H, M, ua, sq = T2, H2, M2, ub, sb
            end
            ok && (th = T; h = H; N = M; done = true; break)
            far = sq; Nf = M; Tf = T
        end
        done || return behind(far, Nf, Tf, ue[i-1])                                 # no solution of the attached equations beyond this point: the layer has separated
    end
    leaves ? behind(s[n], N, th, ue[n]) : (s[n], :limit, N, s[n])
end

"""
    friction_turns(s, f, last) -> place

Where the friction f at the places s (positive downstream), once it has run downstream, turns backwards for three places running: the zero between the two
places. Inf where it does not before `last`: behind the station in use the layer is turbulent, and its separation says nothing of a laminar one.
"""
function friction_turns(s::AbstractVector, f::AbstractVector, last::Real)
    a = findfirst(>(0), f); a === nothing && return Inf
    for j in a+1:length(s)-2
        s[j] < last || return Inf
        f[j] < 0 && f[j+1] < 0 && f[j+2] < 0 && return s[j-1] + (s[j] - s[j-1])*f[j-1]/(f[j-1] - f[j])
    end
    Inf
end

"""
    read_transition!(t, cp, re, cf=nothing) -> t

The stations that the surface pressure coefficients `cp` (one per face, in t.faces' order) ask for, into t.up and t.lo; with the wall friction `cf` (in the same order,
positive towards increasing S) a layer has also separated where the friction turns backwards ahead of its station.
"""
function read_transition!(t::Transition, cp::AbstractVector, re::Real, cf::Union{Nothing,AbstractVector}=nothing)
    n = length(cp); sm = [0.5*(t.S[k] + t.S[k+1]) for k in 1:n]; ue = sqrt.(max.(1 .- cp, 0.0)); k = clamp(argmax([t.x[i] < 0.5 ? cp[i] : -Inf for i in 1:n]), 2, n - 1)
    a, b = (cp[k] - cp[k-1])/(sm[k] - sm[k-1]), (cp[k+1] - cp[k])/(sm[k+1] - sm[k])          # the stagnation point: the parabola through the largest Cp
    s0 = b < a ? clamp(0.5*(sm[k-1] + sm[k]) + 0.5*(sm[k+1] - sm[k-1])*a/(a - b), sm[k-1], sm[k+1]) : sm[k]
    function side(idx, sgn, xmax, now)
        g = [sgn*(sm[i] - s0) for i in idx]
        q, how, _, e = cf === nothing ? laminar_end(g, ue[idx], re, t.ncrit) : laminar_end(g, ue[idx], re, t.ncrit, friction_turns(g, sgn .* cf[idx], sgn*(now - s0)))
        s = s0 + sgn*q; e = s0 + sgn*e; sgn*(s - xmax) >= 0 ? (xmax, :limit, sgn*(e - xmax) >= 0 ? xmax : e) : (s, how, e)
    end
    t.up.r, t.up.how, t.up.sep = side([i for i in 1:n if sm[i] > s0], 1, station_of(t, TRANSITION_XMAX, 1), t.up.s)
    t.lo.r, t.lo.how, t.lo.sep = side([i for i in n:-1:1 if sm[i] < s0], -1, station_of(t, TRANSITION_XMAX, -1), t.lo.s)
    t
end
"The wall friction along S on the faces of t, from the viscous force (fx, fy) on the mesh's wall faces; its sign and its zeros are all that is read of it."
wall_friction(t::Transition, fx::AbstractVector, fy::AbstractVector) = (fx[t.at] .* t.tx .+ fy[t.at] .* t.ty) ./ diff(t.S)
const TRANSITION_HOLD = 5e-4         # while the flow forms a station rests when its next move would be no longer than this, chords
const TRANSITION_NEAR = 2e-3         # a converged reading this near its station is accepted
const TRANSITION_JUMP = 5e-3         # and one that jumps between two stations this near each other
"""
    move_station!(q) -> way

While the flow forms: move a station to its last reading, but no further than its longest move, which is half the last move when it turns round and doubles
from the third move in one direction on. It rests when the move would be short, and goes on when the reading has left it by 0.01 chord. The flow answers a
move late, so no more than a good place to start from is sought here.
"""
function move_station!(q::Station)
    gap = q.r - q.s
    if q.rest; abs(gap) > 1e-2 || return 0.0; q.rest = false; q.longest = 0.02; q.last = 0.0; q.same = 0; end
    gap*q.last < 0 ? (q.longest = max(abs(q.last)/2, TRANSITION_HOLD); q.same = 0) : gap*q.last > 0 && (q.same += 1; q.same >= 2 && (q.longest *= 2))
    d = clamp(gap, -q.longest, q.longest); abs(d) <= TRANSITION_HOLD && (q.rest = true; return 0.0)
    q.s += d; q.last = d
    abs(d)
end
"""
    settle_station!(q, other, lo, hi) -> way

After a converged flow the reading is the station's own: 0 when it is near enough, or when it jumps between two stations close to each other, as it does
where the layer nearly separates. Else the way to the next try: the reading itself first, then the crossing of the straight line through the last two tries
and, every other time between a station that is too far forward and one too far back, the middle of the two, so that the search ends. `other`: the other
side's station at this reading; a limit taken before it moved no longer holds when the two limits meet, unless they do so within such a jump and the reading is itself no
farther: another round would move the station by less than that. The next tries then start short and double, since a long one would move the other side again. Tries stay between `lo` and `hi`.
"""
function settle_station!(q::Station, other::Real, lo::Real, hi::Real)
    gap = q.r - q.s; abs(gap) <= TRANSITION_NEAR && return 0.0
    p, gp = gap > 0 ? (q.a, q.ga) : (q.b, q.gb)                                     # the last try on the same side
    gap > 0 ? (q.a = q.s; q.ga = gap; q.oa = other) : (q.b = q.s; q.gb = gap; q.ob = other)
    if q.b - q.a < TRANSITION_JUMP
        (abs(q.oa - q.ob) <= TRANSITION_NEAR || q.b - q.a > -TRANSITION_JUMP && abs(gap) <= TRANSITION_JUMP) && return 0.0
        gap > 0 ? (q.b = Inf) : (q.a = -Inf); q.longest = TRANSITION_JUMP
    end
    q.tries += 1; q.tries > TRANSITION_TRIES && return 0.0
    if isfinite(q.a) && isfinite(q.b)
        x = iseven(q.tries) ? 0.5*(q.a + q.b) : q.a + (q.b - q.a)*q.ga/(q.ga - q.gb); e = 0.1*(q.b - q.a); x = clamp(x, q.a + e, q.b - e)
    else
        x = q.r; isfinite(p) && gap != gp && (z = q.s - gap*(q.s - p)/(gap - gp); (z - q.s)*gap > 0 && (x = q.s + clamp((z - q.s)/gap, 1.0, 5.0)*gap))
    end
    x = clamp(q.s + clamp(x - q.s, -q.longest, q.longest), lo, hi); q.longest *= 2
    way = abs(x - q.s); q.s = x
    way
end
"The stations left far from their readings; none while the flow still forms and there are moves left."
left_far(t::Transition) = t.exact || t.moves >= TRANSITION_MOVES ? [q for q in (t.up, t.lo) if abs(q.r - q.s) > TRANSITION_FAR] : Station[]
"""
With sst_ncrit_friction = :auto, a station left far from its reading and a march that is stuck, or a coarse start's that ends so (SteadyOptions.tr_trial): the wall friction is read
from here on, and the stations begin anew from where they stand, with short moves first, since the march is accelerated by now. True when it has been taken up.
"""
function take_up!(t::Transition)
    t.auto && !t.friction && !isempty(left_far(t)) || return false
    restart_transition!(t, t.up.s, t.lo.s); t.up.longest = t.lo.longest = TRANSITION_FIRST; t.friction = true
end
"""
Stations left far from their readings in a march that no longer gets on (`stuck`): a station left inside a bubble can be the reason (reviews of 29 Dec 2026). With the
friction read as well they go half the way to their readings, and what converged readings have bracketed holds no longer; without it nothing moves them (:auto: take_up!).
While the march gets on, nothing happens here.
"""
function go_on!(t::Transition, stuck::Bool)
    stuck || return false; far = left_far(t); isempty(far) && return false
    if t.friction; for q in far; q.rest = false; q.longest = abs(q.r - q.s)/2; q.last = 0.0; q.same = 0; q.a = -Inf; q.b = Inf; end; return true; end
    take_up!(t); false
end
"""
    follow_transition!(t, met, stuck=false) -> way

One reading's worth of moving; `met`: the flow is at its tolerances; `stuck`: the march no longer gets on (SteadyOptions.tr_hold). The longer way of the two stations; 0: they stay.
"""
function follow_transition!(t::Transition, met::Bool, stuck::Bool=false)
    met && !t.exact && (t.exact = true; t.up.longest = t.lo.longest = Inf)
    su, sl = t.up.s, t.lo.s; su >= sl || (su = sl = 0.5*(su + sl))
    way = met ? max(settle_station!(t.up, sl, sl, station_of(t, TRANSITION_XMAX, 1)), settle_station!(t.lo, su, station_of(t, TRANSITION_XMAX, -1), su)) :
        (!t.exact && t.moves < TRANSITION_MOVES) || go_on!(t, stuck) ? max(move_station!(t.up), move_station!(t.lo)) : 0.0
    way > 0 && (t.moves += 1)
    way
end
"The stations of a start, with nothing learnt from earlier readings; `handed`: they come from the coarsened mesh and are near the answer. What they are read from stays."
function restart_transition!(t::Transition, su::Real, sl::Real; handed::Bool=t.handed)
    t.up = Station(su); t.lo = Station(sl); t.moves = 0; t.exact = false; t.handed = handed; t.back = 0
    for q in (t.up, t.lo); q.rest = false; handed && (q.longest = 0.1); end
    t
end
"Both stations stand near their readings: else no pair was found that the flow agrees with, and the loads depend on the stations by that much."
settled(t::Transition) = t.ncrit == 0 || max(abs(t.up.r - t.up.s), abs(t.lo.r - t.lo.s)) <= TRANSITION_FAR
"""
The coarsened mesh's stations as the start on this one, with what they were read from: a friction taken up there is read here from the first step on, provided that it
brought the stations near their readings there (a stuck march can end without that: the pressure alone then has its turn here).
"""
function hand_on!(t::Transition, from::Transition)
    xu, xl = transition_stations(from); restart_transition!(t, station_of(t, xu, 1), station_of(t, xl, -1); handed=true); t.friction = from.friction && (!from.auto || settled(from))
    t
end
"The same as transition_line, for a result file. `moves`: since the friction was taken up, where it was."
function transition_record(t::Transition)
    u, l = transition_stations(t); a, b = transition_reading(t)
    d = Dict{String,Any}("upper"=>u, "lower"=>l, "upper_ends_at"=>string(t.up.how), "lower_ends_at"=>string(t.lo.how), "ncrit"=>t.ncrit, "moves"=>t.moves, "upper_reading"=>a, "lower_reading"=>b,
        "upper_attached_to"=>_interp1(t.S, t.x, t.up.sep), "lower_attached_to"=>_interp1(t.S, t.x, t.lo.sep), "separation"=>t.friction ? "pressure and friction" : "pressure", "settled"=>settled(t))
    t.back > 0 && (d["returned_to_step"] = t.back); d
end
"The run's stations and the reading at its end, in one line."
function transition_line(t::Transition)
    u, l = transition_stations(t); a, b = transition_reading(t)
    t.ncrit == 0 ? @sprintf("PB TRANSITION: given, upper=%.6f lower=%.6f", u, l) :
        @sprintf("PB TRANSITION: predicted, ncrit=%.4g upper=%.6f (%s) lower=%.6f (%s) moves=%d reading_upper=%.6f reading_lower=%.6f", t.ncrit, u, t.up.how, l, t.lo.how, t.moves, a, b)*(t.friction ? " separation=friction" : "")*(t.back > 0 ? " returned_to_step=$(t.back)" : "")*(settled(t) ? "" : " settled=no")
end
