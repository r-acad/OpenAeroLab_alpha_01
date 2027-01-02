# Stage 21 (development notes section 117, 2 Dec 2026; the user: "Built it and use the same parameters and operating conditions as the
# paper"): the separation constraint of Abdul-Kaiyoom, Yildirim, Gray and Martins, "Airfoil Separation Constraint Formulation for
# Aerodynamic Shape Optimization", J. Aircraft 2024, at an off-design low-speed point of fixed lift (the paper: M 0.35, Re 6.1e6,
# C_l 1.15, the area-averaged sensor of the upper surface <= 10 %), evaluated with JXfoil for jx_worker.jl (included there; needs
# the JXfoil of branch jxfoil-dual-derivatives). The paper's local sensor is chi = (1 - cos theta)/2, theta the angle between the
# near-wall velocity and the surface tangent (0 attached, 1 reversed). An integral boundary layer carries the near-wall flow
# direction in the sign of the skin friction, so here cos theta = cf / sqrt(cf^2 + eps^2) (a smooth sign, eps a small skin
# friction, default 1e-4 against attached turbulent values of 2e-3 to 4e-3), and the sensor is its arc-length average over the
# upper boundary layer (stagnation point to trailing edge). JXfoil's viscous path is incompressible: at fixed lift the M 0.35
# pressure distribution is the incompressible one to Prandtl-Glauert order, so the point is evaluated at M 0 and the target lift.
#   sepd <re> <ncrit> <cl> <eps> [grad]   the sensor at fixed lift (and, with grad and a directions file, its gradient at fixed
#        lift: the dual restart of the converged solution with the incidence as an extra direction, eliminated as
#        d chi/dv|_cl = d chi/dv - d chi/dalpha (d cl/dv) / (d cl/dalpha))
isdefined(@__MODULE__, :JX_MODEL) || include(joinpath(@__DIR__, "jx_equations.jl"))      # (30 Dec 2026) XFOIL's equations unless named otherwise

"The smooth separation sensor: chi_k = (1 - cf_k / sqrt(cf_k^2 + eps^2)) / 2, averaged over the arc length xi (trapezoids)."
function sep_sensor(xi, cf; eps)
    chi = [(1 - c / sqrt(c * c + eps * eps)) / 2 for c in cf]
    s = zero(eltype(chi))
    for k in 1:length(xi)-1
        s += (chi[k] + chi[k+1]) / 2 * (xi[k+1] - xi[k])
    end
    return s / (xi[end] - xi[1])
end
sep_sensor(r; eps) = sep_sensor(r.upper.x, [q.cf for q in r.upper.secondary]; eps=eps)   # of a CoupledCaseResult

"One viscous solve without JXfoil's branch verification and continuation audit (deterministic, about 0.3 s), seeded when given."
fastsolve(af, a; re, ncrit, seed=nothing) = first(JXfoil._solve_coupled_case_viscal_impl(af, a; reynolds=re, ncrit=ncrit, model=JX_MODEL,
    continuation_seed=seed, converged_branch_verify=false, plateau_verify=false, capture_trace=false))

"""The viscous solution at lift `cl` (secant on the incidence from the inviscid estimate, each solve seeded by the last): returns
(result, alpha, solves, status)."""
function fixed_lift(af; re, ncrit, cl, tol=1e-4, maxit=15)
    i1 = solve_inviscid_case(af, 0.0).cl; i2 = solve_inviscid_case(af, 4.0).cl
    a1 = 4.0 * (cl - i1) / (i2 - i1); r1 = fastsolve(af, a1; re=re, ncrit=ncrit)
    a2 = a1 + (cl - r1.cl) / 0.1; r2 = fastsolve(af, a2; re=re, ncrit=ncrit, seed=r1); n = 2
    while abs(r2.cl - cl) > tol && n < maxit
        s = (r2.cl - r1.cl) / (a2 - a1)
        (isfinite(s) && s > 0.01) || (s = 0.1)
        a3 = a2 + clamp((cl - r2.cl) / s, -2.0, 2.0)
        r1, a1 = r2, a2; r2 = fastsolve(af, a3; re=re, ncrit=ncrit, seed=r2); a2 = a3; n += 1
    end
    ok = r2.provenance.converged && abs(r2.cl - cl) <= tol
    return (r2, a2, n, ok ? "fixed_lift" : (r2.provenance.converged ? "lift_not_reached" : "not_converged"))
end

"""The separation sensor at fixed lift and (with `dirs`) its gradient at fixed lift: (chi, alpha, cl, status, gradient or nothing,
gradient status)."""
function sep_grad(af, dirs; re, ncrit, cl, eps)
    r, a, n, st = fixed_lift(af; re=re, ncrit=ncrit, cl=cl)
    st == "fixed_lift" || return (NaN, a, r.cl, st, nothing, "none")
    chi = sep_sensor(r; eps=eps)
    dirs === nothing && return (chi, a, r.cl, st, nothing, "not_requested")
    m = size(dirs[1], 2)
    g = viscal_derivatives(dual_airfoil(af, dirs...; extra=1), dual_scalar(a, m + 1, m + 1), r; reynolds=re, ncrit=ncrit, model=JX_MODEL, deriv_tol=1e-4)
    g.converged || return (chi, a, r.cl, st, nothing, "restart:" * string(g.status))
    xi, cf = viscal_side_cf(g.state, 1; flow=g.flow)
    gC = jx_gradient(sep_sensor(xi, cf; eps=eps)); gL = jx_gradient(g.cl)
    abs(gL[m+1]) > 1e-6 || return (chi, a, r.cl, st, nothing, "flat_lift")
    return (chi, a, r.cl, st, gC[1:m] .- gC[m+1] .* gL[1:m] ./ gL[m+1], "dual")
end

# (2 Dec 2026; the user: "make sure the arc drawn to represent the deflected control surface is geometrically correct (draw an
# inscribed circle in the airfoil centered on the hinge line)") The flap construction of every reading below: JXfoil deflect_flap
# arc=:inscribed (hinge at the centre of the circle inscribed on the hinge line, the opening side along that circle) or :xfoil (the
# first version, the hinge at mid-thickness); from the environment variable JXFLAP_ARC. Default inscribed since 30 Dec 2026 (the user: a control's leading
# edge is ALWAYS round; the same outline as the app's, cross_20261230/r5_nose.jl). The readings of 2 Dec before the round nose used xfoil: name it to repeat them.
const FLAP_ARC = Symbol(get(ENV, "JXFLAP_ARC", "inscribed"))
FLAP_ARC in (:xfoil, :inscribed) || error("JXFLAP_ARC=xfoil or inscribed")
# (6 Dec 2026; KS 117, rcl run 5) JXFLAP_MERGE (default 0: off, and the call below is then the old one): deflect_flap's merge. From
# iteration 7 of rcl run 5's leg an outline node lay within 4e-6 chord of the intersection on the closing side of the +30 deg flap
# (the outline nodes keep the start's parameters, so they drift past the hinge as the design changes); the sliver segment made the
# dual gradients of both +30 deg readings 10 to 20 times larger than the finite changes (flap_nodes_probe.jl, pdr_micro_probe.jl).
const FLAP_MERGE = parse(Float64, get(ENV, "JXFLAP_MERGE", "0"))
flapped(af, xhinge, delta) = FLAP_MERGE > 0 ? deflect_flap(af, xhinge, delta; arc=FLAP_ARC, merge=FLAP_MERGE) : deflect_flap(af, xhinge, delta; arc=FLAP_ARC)

# ---- control power (2 Dec 2026; the user: tail surfaces, controls deflected +-30 deg about a hinge at x/c 0.70, positive and
# negative stall, targets and separation lengths from the seed). The control is deflected by JXfoil deflect_flap (plain flap,
# hinge at mid-thickness); the suction side is the upper surface for delta > 0 and the lower for delta < 0.

"""(2 Dec 2026, control power) The viscous solution at lift `cl` near the extreme lift, as a polar reaches it: a continuation in steps
of `da` degrees from incidence `a0` (0, as JXfoil's polar driver anchors its sweeps; first backwards if the lift there is already
beyond the target), each solve seeded by the last, until the lift passes the
target, then the Illinois bracket on that step, every solve seeded by the bracket's attached-side end (a fixed seed, so that the lift
is one function of the incidence; the secant of fixed_lift, each solve seeded by the last, wandered near the extreme on the tail seed
at +30 deg). Returns (result, alpha, solves, status, bracket): fixed_lift, extreme_below_target (the lift stopped rising first),
not_converged or lift_not_reached; and fixed_lift_bracket when the bracket closes (narrower than `amin` degrees, or `maxbracket`
solves) without reaching the tolerance: JXfoil's lift can jump inside it (the tail seed at -30 deg: between -11.3 and -11.7 deg
the lift is not monotone and depends on the seed, the separation point stepping across a panel); then bracket = (lower result,
its incidence, upper result, its incidence), two converged solutions on either side of the target, and the result is the nearer."""
function fixed_lift_cont(af; re, ncrit, cl, tol=3e-4, da=1.0, a0=0.0, maxsteps=40, maxbracket=20, amin=0.005)
    s = sign(cl); a = a0; r = fastsolve(af, a; re=re, ncrit=ncrit); n = 1
    r.provenance.converged || return (r, a, n, "not_converged", nothing)
    while s * (r.cl - cl) >= 0                                               # already beyond the target: back off first
        n >= maxsteps && return (r, a, n, "lift_not_reached", nothing)
        a -= s * da; r = fastsolve(af, a; re=re, ncrit=ncrit, seed=r); n += 1
        r.provenance.converged || return (r, a, n, "not_converged", nothing)
    end
    rl, al = r, a
    # (2 Dec 2026) the lift has stopped rising only after three points below its running maximum: the continuation lands on
    # another branch for single points (the seed with the inscribed flap at +30 deg: 1.952 at 8 deg, 1.927 at 9, 1.760 at 14 between
    # 2.094 and 2.099; the verified polar is smooth there), and one such point read as the extreme gave extreme_below_target
    best = s * r.cl; below = 0
    while s * (r.cl - cl) < 0
        n >= maxsteps && return (r, a, n, "lift_not_reached", nothing)
        rn = fastsolve(af, a + s * da; re=re, ncrit=ncrit, seed=r); n += 1
        rn.provenance.converged || return (rn, a + s * da, n, "not_converged", nothing)
        s * rn.cl > best ? (best = s * rn.cl; below = 0) : (below += 1)
        below >= 3 && return (rn, a + s * da, n, "extreme_below_target", nothing)
        rl, al = r, a; r, a = rn, a + s * da
    end
    abs(r.cl - cl) <= tol && return (r, a, n, "fixed_lift", nothing)
    rh = r; fl = rl.cl - cl; ah = a; fh = r.cl - cl; seed = rl; side = 0
    for k in 1:maxbracket
        abs(ah - al) < amin && break
        am = (al * fh - ah * fl) / (fh - fl); q = fastsolve(af, am; re=re, ncrit=ncrit, seed=seed); n += 1
        q.provenance.converged || break
        f = q.cl - cl; abs(f) <= tol && return (q, am, n, "fixed_lift", nothing)
        if s * f < 0
            al, fl, rl = am, f, q; side == -1 && (fh /= 2); side = -1
        else
            ah, fh, rh = am, f, q; side == 1 && (fl /= 2); side = 1
        end
    end
    near = abs(rl.cl - cl) <= abs(rh.cl - cl)
    return (near ? rl : rh, near ? al : ah, n, "fixed_lift_bracket", (rl, al, rh, ah))
end

"The smooth separated length of a surface: the integral of chi
 = (1 - cf/sqrt(cf^2 + eps^2))/2 along its arc length (chord units)."
function sep_length(xi, cf; eps)
    chi = [(1 - c / sqrt(c * c + eps * eps)) / 2 for c in cf]
    s = zero(eltype(chi))
    for k in 1:length(xi)-1
        s += (chi[k] + chi[k+1]) / 2 * (xi[k+1] - xi[k])
    end
    return s
end
"The separation measure of a CoupledCaseResult on side 1 (upper) or 2 (lower): :length (sep_length) or :fraction (sep_sensor)."
function sep_measure(r, side, kind; eps)
    s = side == 1 ? r.upper : r.lower; cf = [q.cf for q in s.secondary]
    kind == :length ? sep_length(s.x, cf; eps=eps) : sep_sensor(s.x, cf; eps=eps)
end

"""The separation measure at fixed lift `cl` with the control deflected by `delta` about `xhinge` (none when delta == 0), on `side`,
and (with `dirs`) its gradient at fixed lift: (value, alpha, cl, status, gradient or nothing, gradient status)."""
function ctrl_grad(af, dirs; re, ncrit, cl, eps, xhinge, delta, side, kind)
    afe = delta == 0 ? af : flapped(af, xhinge, delta)
    # lift to 3e-4 in up to 25 solves: near the extreme lift JXfoil's Float32 noise in C_l is about 1e-4, so a 1e-4 secant can hover
    # (the seed at +30 deg reached it on its 15th and last solve); 1e-4 in C_l moves the separated length by about 6e-6
    r, a, n, st, br = fixed_lift_cont(afe; re=re, ncrit=ncrit, cl=cl, tol=3e-4)
    st in ("fixed_lift", "fixed_lift_bracket") || return (NaN, a, r.cl, st, nothing, "none")
    if br === nothing
        v = sep_measure(r, side, kind; eps=eps)
    else                                                                     # interpolated in the lift across the jump
        w = (cl - br[1].cl) / (br[3].cl - br[1].cl)
        v = (1 - w) * sep_measure(br[1], side, kind; eps=eps) + w * sep_measure(br[3], side, kind; eps=eps)
    end
    dirs === nothing && return (v, a, r.cl, st, nothing, "not_requested")
    m = size(dirs[1], 2); afd = dual_airfoil(af, dirs...; extra=1)
    afde = delta == 0 ? afd : flapped(afd, xhinge, delta)
    g = viscal_derivatives(afde, dual_scalar(a, m + 1, m + 1), r; reynolds=re, ncrit=ncrit, model=JX_MODEL, deriv_tol=1e-4, deriv_max_iter=120)
    # until 2 January 2027 the derivative parts could stall at a relative change of 1e-4 to 1e-3 (single precision, near the extreme lift). They now
    # settle in double precision, as a rule in 3 or 4 steps; a change below 2e-3 is still taken (the gradient's relative error is of that order)
    (g.converged || g.change < 2e-3) || return (v, a, r.cl, st, nothing, "restart:" * string(g.status) * @sprintf("_%.1e", g.change))
    xi, cf = viscal_side_cf(g.state, side; flow=g.flow)
    vd = kind == :length ? sep_length(xi, cf; eps=eps) : sep_sensor(xi, cf; eps=eps)
    gC = jx_gradient(vd); gL = jx_gradient(g.cl)
    abs(gL[m+1]) > 1e-6 || return (v, a, r.cl, st, nothing, "flat_lift")
    return (v, a, r.cl, st, gC[1:m] .- gC[m+1] .* gL[1:m] ./ gL[m+1], "dual")
end

"""The seed's control power on one side: its polar with the control deflected (JXfoil's verified polar driver), the robust
extreme lift (clmax_robust.jl on s*C_l, s the sign of delta; rejection tolerance 0.06: clustered dips defeated 0.03), the target
factor * extreme and the seed's separation measure at the target (ctrl_grad at fixed lift): (target, measure, extreme, alpha at the
extreme, fit status, target status, dropped points)."""
function ctrl_ref(af; re, ncrit, xhinge, delta, factor, eps, side, kind)
    s = delta > 0 ? 1.0 : -1.0; afe = flapped(af, xhinge, delta)
    alphas = delta > 0 ? collect(-4.0:1.0:22.0) : collect(-22.0:1.0:4.0)
    R = solve_coupled_polar_viscal(afe, alphas; reynolds=re, ncrit=ncrit, model=JX_MODEL, sweep_anchor=0.0)
    ok = sort([(r.alpha_deg, s * r.cl) for r in R if r.provenance.converged && isfinite(r.cl)])
    kept, dropped = despike_sym(ok; tol=0.06); rb = clmax_fit(kept)
    target = s * factor * rb[1]
    v = ctrl_grad(af, nothing; re=re, ncrit=ncrit, cl=target, eps=eps, xhinge=xhinge, delta=delta, side=side, kind=kind)
    return (target, v[1], s * rb[1], rb[2], rb[4], v[4], length(dropped))
end

"""(2 Dec 2026, control power; development notes section 117, t83 Amendment 3) The extreme lift with the control deflected by `delta` about
`xhinge`, as a magnitude v = s C_l,extreme (s the sign of delta), and (with `dirs`) its gradient: a continuation from 0 deg in steps
of s*`da` (fastsolve, each solve seeded by the last) until s*C_l has fallen below its running maximum at three points (or 25 deg),
the symmetric rejection of clmax_robust.jl (tolerance `tol`) and the quadratic fit round the largest point (`window` points), on
the mirrored polar (s*alpha, s*C_l); the gradient is the same fit through the dual restarts of the fit's points, refused as fragile
when a restart is unsettled (relative change above 2e-3) or a point's gradient exceeds GFRAG times their median. Why: on the
t83 ramp the 11 %-thick control-power design reached a flap-down extreme equal to the separated-length constraint's target
(2.5 % below the seed's) while its separated length at the target stayed under the limit; the lift cliff is abrupt on thinner
sections. Returns (v, alpha at the extreme, points, fit status, gradient or nothing, gradient status)."""
function ctrl_extreme(af, dirs; re, ncrit, xhinge, delta, da=1.0, tol=0.06, window=5, amax=25.0)
    s = delta > 0 ? 1.0 : -1.0; afe = flapped(af, xhinge, delta)
    R = Dict{Float64,Any}(); a = 0.0; r = fastsolve(afe, a; re=re, ncrit=ncrit); R[a] = r
    best = r.provenance.converged ? s * r.cl : -Inf; below = 0; fails = 0
    while below < 3 && fails < 2 && abs(a) < amax
        a += s * da; q = fastsolve(afe, a; re=re, ncrit=ncrit, seed=r)
        if q.provenance.converged && isfinite(q.cl)
            R[a] = q; r = q; fails = 0
            s * q.cl > best ? (best = s * q.cl; below = 0) : (below += 1)
        else
            fails += 1
        end
    end
    ok = sort([(s * al, s * q.cl) for (al, q) in R if q.provenance.converged && isfinite(q.cl)])
    kept, dropped = despike_sym(ok; tol=tol)
    length(kept) < 3 && return (NaN, NaN, length(ok), "too_few_points", nothing, "none")
    rb = clmax_fit(kept; window=window)
    dirs === nothing && return (rb[1], s * rb[2], length(ok), rb[4], nothing, "not_requested")
    rb[4] in ("fit_vertex", "largest_point") || return (rb[1], s * rb[2], length(ok), rb[4], nothing, "refused:" * rb[4])
    afde = flapped(dual_airfoil(af, dirs...), xhinge, delta); pts = Tuple{Float64,Any}[]; norms = Float64[]; bad = String[]
    for p in rb[3]
        al = s * p[1]
        g = viscal_derivatives(afde, al, R[al]; reynolds=re, ncrit=ncrit, model=JX_MODEL, deriv_tol=1e-4, deriv_max_iter=120)
        (g.converged || g.change < 2e-3) || push!(bad, @sprintf("%.0f:%s", al, g.status))
        push!(pts, (p[1], s * g.cl)); push!(norms, sqrt(sum(abs2, jx_gradient(g.cl))))
    end
    med = _median(norms)
    for (p, nm) in zip(pts, norms)
        (isfinite(nm) && nm <= GFRAG * med) || push!(bad, @sprintf("%.0f:gradient_%.0fx_median", s * p[1], nm / med))
    end
    isempty(bad) || return (rb[1], s * rb[2], length(ok), rb[4], nothing, "fragile:" * join(bad, ","))
    rd = clmax_fit(pts; window=window)
    return (rb[1], s * rb[2], length(ok), rb[4], jx_gradient(rd[1]), "dual")
end

"""(2 Dec 2026, control power; development notes section 117, t83 Amendment 3; the user chose "Add a leading-edge stall rule") The pressure
difference rule of Valarezo and Chin on the section with the control deflected by `delta` about `xhinge`: the inviscid lift
magnitude v = s C_l at the incidence where the suction side's leading-edge pressure difference, Cp at the trailing edge minus the
lowest Cp of the suction side ahead of x/c `xfront` (upper side for delta > 0, lower for delta < 0; ahead of the hinge, so the
knuckle's own suction peak is left out), first reaches `dcrit`; incidence scanned from 0 in steps of s*`da`, the other way when it is already reached at 0 (incompressible,
XFOIL's 160-panel repaneling), then bisection. With `dirs`: its gradient at a fixed pressure difference (the dual solve with the
incidence as an extra direction, eliminated as in pdr_grad). Why: the separated-length constraint missed the abrupt leading-edge
stall of the thinner ramp designs. Returns (v, alpha, evaluations, status, gradient or nothing, gradient status)."""
function ctrl_pdr(af, dirs; xhinge, delta, dcrit, xfront=0.3, a1=24.0, da=1.0)
    s = delta > 0 ? 1.0 : -1.0; afe = flapped(af, xhinge, delta)
    function dle(r)
        n = length(r.cp); ile = argmin([JXfoil._primal(x) for x in r.xnode]); rng = s > 0 ? (1:ile) : (ile:n)
        cpmin = minimum(r.cp[i] for i in rng if r.xnode[i] < xfront)
        (r.cp[1] + r.cp[end]) / 2 - cpmin
    end
    nev = 0
    ev(am) = (nev += 1; r = solve_inviscid_case(afe, s * am); (s * r.cl, dle(r)))
    lo = 0.0; c0 = ev(lo); hi = NaN
    if c0[2] >= dcrit                                                 # already past it at 0 deg: scan the other way
        hi = 0.0; lo = NaN
        for am in -da:-da:-a1
            if ev(am)[2] < dcrit; lo = am; break; end
            hi = am
        end
        isnan(lo) && return (NaN, NaN, nev, "not_reached_below", nothing, "none")
    else
        for am in da:da:a1
            if ev(am)[2] >= dcrit; hi = am; break; end
            lo = am
        end
        isnan(hi) && return (NaN, NaN, nev, "not_reached", nothing, "none")
    end
    while hi - lo > 1e-5
        mid = (lo + hi) / 2; ev(mid)[2] >= dcrit ? (hi = mid) : (lo = mid)
    end
    am = (lo + hi) / 2; c = ev(am); a = s * am
    dirs === nothing && return (c[1], a, nev, "bisection", nothing, "not_requested")
    m = size(dirs[1], 2)
    r = solve_inviscid_case(flapped(dual_airfoil(af, dirs...; extra=1), xhinge, delta), dual_scalar(a, m + 1, m + 1))
    gD = jx_gradient(dle(r)); gL = jx_gradient(r.cl)
    abs(gD[m+1]) > 1e-12 || return (c[1], a, nev, "bisection", nothing, "flat_dcp")
    return (c[1], a, nev, "bisection", s .* (gL[1:m] .- gL[m+1] .* gD[1:m] ./ gD[m+1]), "dual")
end
