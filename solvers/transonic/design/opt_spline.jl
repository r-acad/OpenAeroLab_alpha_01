# Stage 21 (development notes section 117, 30 Nov 2026): param=spline of optimize_airfoil.jl. Included by it after opt_sqp.jl; uses its globals
# (kv, num, say, METHOD, SQP, the bounds and their functions). The user, after the twelfth form's nose was found to be a corner: "Let the
# nose radius of curvature be a user's input and use naca's 0006 for this case. Building option 1 with nurbs and step export."
#
# THE DESIGN is a clamped B-spline curve of degree 5 (a NURBS curve whose weights are all 1; spline_core.jl) from the lower trailing
# edge round the nose to the upper trailing edge: C4 everywhere, the nose an interior point. Its two end control points (the trailing
# edge) are fixed; every other control point j moves along a fixed unit direction E_j (the outward normal of the start curve at the
# point's Greville abscissa) by the design variable alpha_j. The surface nodes of the working mesh are the curve at fixed parameters
# u_i (their foot points on the start curve), so a change of the control points moves every node by a smooth vector field, and the mesh
# follows the nodes as in the default mode (deform).
#
# THE STEP is the default mode's in the space of the alpha_j:
#   - gradients: the adjoint node sensitivities to x and y displacements (gradients(...; xy=true)), turned into derivatives with
#     respect to alpha_j by the chain rule dJ/dalpha_j = sum_i N_j(u_i) (dJ/dx_i E_jx + dJ/dy_i E_jy); the geometric bounds' node
#     gradients (per unit length of a normal displacement) likewise through dJ/dx_i = g_i ds_i n_i;
#   - metric: the default mode's low-pass operator in arc length (lowpass_block: keys cutoff, order, atten) applied to the nodes'
#     displacement field, M = Bx' A Bx + By' A By (Bx = B diag(E_x) on the interior nodes), so the step is the steepest descent in the
#     same metric restricted to the curve's displacements; method=sqp keeps its quasi-Newton pairs in the alpha space with H0 = gamma M^-1;
#   - bounds: the default mode's (maximum thickness, the envelope or the range thickness, stations, area, the pitching moment), held to
#     first order in the direction and restored after each trial along their fields M^-1 g in the alpha space; the chord is kept by
#     scaling the control points about the trailing edge (rescale_P); NEW: the radius of curvature is not below rmin anywhere on the
#     curve (|curvature| <= 1/rmin, convex and concave: no notch sharper than the nose), held at the local maxima of |curvature|
#     within a tenth of the bound and restored where a trial crosses it.
# KEYS: param=spline; rmin=<chords> or rmin=naca:<t> (the leading-edge radius 1.1019 t^2 of the NACA 4-digit section of thickness t;
#   no bound without it); splinefrom=<iter_NN.jls of an earlier param=spline run, relative to stage21_design or absolute> (the start
#   curve: that design's spline refitted with knots clustered at its leading edge, onto which the start mesh's nodes are moved;
#   without it the start outline's nodes are fitted); splinekeep=true (30 Nov 2026, with splinefrom: that spline kept as it is, its own
#   knots and control points, the design directions its current normals, instead of the refit; the refit on knots re-clustered at a
#   moved nose missed the fifteenth form's stage-1 curve by 1.5e-4 chord and broke rmin by 8.7 %); knots: sp_hnose (0.0025 chord of arc length within sp_wnose, 0.02, of the leading
#   edge), sp_ratio (1.25), sp_hmax (0.06); or sp_ncp=<n> (1 Dec 2026; the user: "Model the airfoil with 6 control points on the upper
#   surface, 6 on the lower surface and one dedicated to the leading edge"): exactly n control points, interior knots symmetric about
#   the leading edge with intervals growing by sp_ratio from the nose (nose_knots; sp_hnose, sp_wnose, sp_hmax unused), the middle
#   control point at the leading edge; sp_dropup=<i> (2 Dec 2026, with sp_ncp, not with splinekeep; the user: "remove one control
#   point from the upper surface near the nose to restrict the freedom to change concavity and reduce waviness"): that layout with the
#   i-th upper-surface knot from the nose removed, sp_ncp - 1 control points (default 0: unchanged); spline_degree (5); cutnose=<chords> and cutx=<x/c> (0.1): the metric's cut-off a smooth
#   function of the chordwise position, cutnose at the leading edge growing to `cutoff` (see below); fdcheck=<n> (at the start: the design gradient of the drag at fixed
#   lift and of C_m against central finite differences of the trimmed flow at n control points, step fdh (1e-4 chord), and the
#   geometric bounds' gradients; then stop). Not with mode=camber, method=cg, kink or buffet.
# 1 Dec 2026, the user: "Let's introduce stall as a constraint. Use the JXfoil solver in the workspace and use as an additional
# constraint that the CL max, at stall, shall not be smaller than that of the seed airfoil. Let the user define a reference airfoil to
# act as a provider of the minimum nose radius and thickness distribution and remove any curvature growth schedule":
#   clmax=seed | <value> now works with param=spline (opt_constraints.jl explains the key; JXfoil workers): its derivatives in the
#     design variables are one-sided differences, one polar per variable (spline_clmax_gradient);
#   refairfoil=<naca:t | file> (optimize_airfoil.jl): the thickness floor and, here, rmin = the reference's leading-edge radius;
#   spmetric=l2: the step's metric is the L2 norm of the nodes' displacement, M = Bx' W Bx + By' W By with W the nodes' lengths: no
#     low-pass, no cut-off and no cut-off schedule (cutoff, cutnose, cutx unused); the step is the quasi-Newton step in the control
#     points themselves. Default spmetric=lowpass (unchanged).
include(joinpath(@__DIR__, "..", "..", "shared", "curves", "spline_core.jl"))
using Serialization
MODE == "camber" && error("param=spline is for mode=free")
METHOD == "cg" && error("param=spline takes method=sd or method=sqp")
(KINK > 0 || BUFFET_ON) && error("param=spline does not take kink or buffet")
haskey(kv, "replay") && error("param=spline does not take replay (each replayed design would be saved with this run's curve)")   # review of 30 Nov 2026
SP_DEG = Int(num("spline_degree", 5)); SP_DEG >= 4 || error("spline_degree must be at least 4 (C3)")
SP_KW = (hnose=num("sp_hnose", 0.0025), wnose=num("sp_wnose", 0.02), ratio=num("sp_ratio", 1.25), hmax=num("sp_hmax", 0.06), ncp=Int(num("sp_ncp", 0)),
         dropup=Int(num("sp_dropup", 0)))
SP_KW.ncp == 0 || SP_KW.ncp >= SP_DEG + 2 || error("sp_ncp must be 0 (the knot rule of sp_hnose/sp_wnose/sp_hmax) or at least spline_degree + 2")
SP_KW.dropup == 0 || (SP_KW.ncp > 0 && SP_KW.dropup >= 1) || error("sp_dropup=<i> (i >= 1) needs sp_ncp")
SP_KW.dropup > 0 && get(kv, "splinekeep", "false") == "true" && error("sp_dropup builds new knots; splinekeep=true keeps the stored ones (use one or the other)")
"(key refairfoil, a file) The reference's leading-edge radius: 1 / curvature at the smallest x of a curve fitted to its points."
function ref_le_radius(file)
    rx, ry = ref_outline(file); xd, yd = dense_resample(rx, ry)
    S, _ = spline_fit(xd, yd); 1 / abs(spline_kappa(S, spline_le(S).u))
end
ref_radius(a) = startswith(a, "naca:") ? 1.1019 * parse(Float64, a[6:end])^2 : ref_le_radius(a)   # the leading-edge radius of a reference
SP_RMIN = let v = get(kv, "rmin", ""), r = get(kv, "refairfoil", ""), nref = get(kv, "noseref", "")
    !isempty(nref) ? ref_radius(nref) :                                                          # noseref (1 Dec): the nose reference
    !isempty(r) && isempty(v) ? ref_radius(r) :                                                  # rmin, if given, wins over refairfoil (1 Dec)
    isempty(v) ? 0.0 : startswith(v, "naca:") ? 1.1019 * parse(Float64, v[6:end])^2 : parse(Float64, v)
end
SP_RMIN < 0 && error("rmin must be positive")
SP_RLABEL = (haskey(kv, "noseref") ? "noseref " * kv["noseref"] : haskey(kv, "rmin") ? "rmin " * kv["rmin"] : haskey(kv, "refairfoil") ? "refairfoil " * kv["refairfoil"] : "rmin ") *
            (haskey(kv, "thickref") ? " (thickness floor: thickref " * kv["thickref"] * ")" :
             haskey(kv, "refairfoil") && (haskey(kv, "rmin") || haskey(kv, "noseref")) ? " (thickness floor: refairfoil " * kv["refairfoil"] * ")" : "")
SP_L2 = get(kv, "spmetric", "lowpass") == "l2"
get(kv, "spmetric", "lowpass") in ("lowpass", "l2") || error("spmetric=lowpass | l2")
SP_KMAX = SP_RMIN > 0 ? 1 / SP_RMIN : Inf
# cutnose, cutx (30 Nov 2026, opt-in; without cutnose the cut-off is `cutoff` everywhere, unchanged). The user, after the constant cut-off
# of 1.0 chord left the nose's shape frozen (stage 1 of the thirteenth form: nose radius 0.0350 -> 0.0328): "Implement 3, we need more
# freedom in the nose. Make the variable cut-off a smooth function of the chord." The metric's cut-off at the chordwise position x (from
# the leading edge, chords) is
#     cut(x) = cutnose + (cutoff - cutnose) (1 - exp(-(x / cutx)^2)),
# smooth in x and, x growing as the square of the arc length round the nose, smooth across it; the low-pass length ell follows cut
# (lowpass_length) at every row of the order-m difference operator.
SP_CUTNOSE = num("cutnose", NaN); SP_CUTX = num("cutx", 0.1); SP_VARCUT = isfinite(SP_CUTNOSE)
SP_VARCUT && !(0 < SP_CUTNOSE <= cutoff) && error("cutnose must lie between 0 and cutoff (", cutoff, ")")
SP_VARCUT && !(SP_CUTX > 0) && error("cutx must be positive")
(haskey(kv, "cutx") && !SP_VARCUT) && error("cutx needs cutnose")
(SP_L2 && SP_VARCUT) && error("spmetric=l2 has no cut-off: do not give cutnose or cutx")
"The metric's cut-off (chords) at the chordwise position x from the leading edge."
spline_cut(x) = SP_VARCUT ? SP_CUTNOSE + (cutoff - SP_CUTNOSE) * (1 - exp(-(x / SP_CUTX)^2)) : cutoff
"""(key cutnose) The low-pass operator with a length that varies along the contour: W + D' diag(w ell(p)^(2m)) D, D the m-th
difference in the arc length s (derivative_operator), ell at its m-times staggered points p from the cut-off at their chordwise
position (x interpolated in s)."""
function lowpass_block_var(s, ds, x; order)
    D, w = derivative_operator(s, order); T = eltype(s)
    sf = Float64.(s); p = copy(sf); for _ in 1:order; p = (p[1:end-1] .+ p[2:end]) ./ 2; end
    xp = map(p) do q
        k = clamp(searchsortedlast(sf, q), 1, length(sf) - 1); f = (q - sf[k]) / (sf[k+1] - sf[k]); (1 - f) * x[k] + f * x[k+1]
    end
    ellp = T.([lowpass_length(; cutoff=spline_cut(xq), order, atten) for xq in xp])
    spdiagm(0 => ds) + transpose(D) * (spdiagm(0 => w .* ellp .^ (2order)) * D)
end
const SPL = Ref{Any}(nothing)                                # the design curve
const SP_TRIAL = Ref{Any}(nothing); const SP_ACC = Ref{Any}(nothing)   # the last trial's control points; the accepted trial's
const SP_RETRACT_OK = Ref(true)                              # the last restoring pass ended inside every bound (else the trial is refused)
"""(review of 30 Nov 2026) The band within which a curvature peak counts as reached and is held to first order: a twentieth of the
change a step of size a could make at the bound (curvature grows as the displacement times its square), at least 0.2 % of the bound;
the first form held every peak within 10 % of the bound, which could freeze the nose up to 11 % above rmin."""
curv_band(a) = min(0.1 * SP_KMAX, max(0.002 * SP_KMAX, 0.05 * a * SP_KMAX^2))

"Cholesky factor (256-bit) of the metric of the free design variables at the outline of the gradient gr."
function spline_metric(S, gr)
    fr = 2:ncp(S)-1; Bi = S.B[2:end-1, fr]; ell = lowpass_length(; cutoff, order, atten)
    setprecision(BigFloat, 256) do
        A = SP_L2 ? spdiagm(0 => BigFloat.(gr.ds)) :                                   # (spmetric=l2) the displacement's L2 norm alone
            SP_VARCUT ? lowpass_block_var(BigFloat.(arc(gr.x, gr.y)), BigFloat.(gr.ds), gr.x .- minimum(gr.x); order) :
                        lowpass_block(BigFloat.(arc(gr.x, gr.y)), BigFloat.(gr.ds); ell, order)
        Bb = BigFloat.(Bi); Bx = Bb * spdiagm(0 => BigFloat.(S.E[fr, 1])); By = Bb * spdiagm(0 => BigFloat.(S.E[fr, 2]))
        cholesky(Symmetric(Matrix(transpose(Bx) * (A * Bx) + transpose(By) * (A * By))))
    end
end
"""(key clmax) Derivatives of the low-speed maximum lift with respect to the free design variables: one-sided differences of JXfoil's
value (jx_clmax: one polar per variable, run by the workers side by side) for a change clmax_h (2e-3 chord) of each control point along
its direction, the chord scaled back to 1 as in a trial (rescale_P). A failed polar gives no information: its derivative is 0. Returns
the derivatives and the polars' results."""
function spline_clmax_gradient(S, base, astall; h=num("clmax_h", 2e-3), batch=false)
    outs = Tuple{Vector{Float64},Vector{Float64}}[]
    if batch                                    # (1 Dec 2026, clmaxbase=batch) the outline itself first, on the same window as the rest
        Pn, _ = rescale_P(S, copy(S.P)); Q = S.B * Pn; push!(outs, (Q[:, 1], Q[:, 2]))
    end
    for j in 2:ncp(S)-1
        P = copy(S.P); P[j, 1] += h * S.E[j, 1]; P[j, 2] += h * S.E[j, 2]
        Pn, _ = rescale_P(S, P); Q = S.B * Pn; push!(outs, (Q[:, 1], Q[:, 2]))
    end
    sw = stall_sweep(astall); res = jx_clmax(outs; a0=sw.a0, a1=sw.a1)
    b0 = (base, astall, "given")
    if batch
        b0 = popfirst!(res); isfinite(b0[1]) && (base = b0[1])
    end
    [isfinite(r[1]) ? (r[1] - base) / h : 0.0 for r in res], res, b0
end
"""(2 Dec 2026, keys clmaxgrad=dual, pdrgrad=dual) The curve's nodes for the design (the chord rescaled as in a trial) and their
derivatives in the design variables (each control point moved along its direction, the chord rescale included): central
differences of the smooth Float64 geometry with step h (error about 1e-12). Returns (qx, qy, dX, dY), dX and dY nodes x variables."""
function spline_directions(S; h=1e-6)
    Pn, _ = rescale_P(S, copy(S.P)); Q = S.B * Pn
    m = ncp(S) - 2; n = size(Q, 1); dX = zeros(n, m); dY = zeros(n, m)
    for (k, j) in enumerate(2:ncp(S)-1)
        Pp = copy(S.P); Pp[j, 1] += h * S.E[j, 1]; Pp[j, 2] += h * S.E[j, 2]
        Pm = copy(S.P); Pm[j, 1] -= h * S.E[j, 1]; Pm[j, 2] -= h * S.E[j, 2]
        Qp = S.B * rescale_P(S, Pp)[1]; Qm = S.B * rescale_P(S, Pm)[1]
        dX[:, k] = (Qp[:, 1] .- Qm[:, 1]) ./ (2h); dY[:, k] = (Qp[:, 2] .- Qm[:, 2]) ./ (2h)
    end
    return Q[:, 1], Q[:, 2], dX, dY
end
"""(2 Dec 2026) The curve's nodes for the design itself (first) and for each design variable moved by h along its direction (the chord
rescaled as in a trial): the outlines whose functionals give one-sided derivatives (leading-edge sharpness, pressure difference rule)."""
function spline_perturbed(S, h)
    outs = Tuple{Vector{Float64},Vector{Float64}}[]
    Pn, _ = rescale_P(S, copy(S.P)); Q = S.B * Pn; push!(outs, (Q[:, 1], Q[:, 2]))
    for j in 2:ncp(S)-1
        P = copy(S.P); P[j, 1] += h * S.E[j, 1]; P[j, 2] += h * S.E[j, 2]
        Pn, _ = rescale_P(S, P); Q = S.B * Pn; push!(outs, (Q[:, 1], Q[:, 2]))
    end
    outs
end
"M^-1 v (a design vector from a gradient), in 256-bit arithmetic."
metric_solve(F, v) = setprecision(BigFloat, 256) do; Float64.(F \ BigFloat.(v)); end
"Derivatives with respect to the free design variables of a functional whose sensitivities to x and y displacements of the interior nodes are gx, gy."
alpha_grad_xy(S, gx, gy) = (fr = 2:ncp(S)-1; Bi = S.B[2:end-1, :]; ((transpose(Bi) * gx) .* S.E[:, 1] .+ (transpose(Bi) * gy) .* S.E[:, 2])[fr])
"The same for a node gradient per unit length of a normal displacement (the default mode's form)."
alpha_grad_normal(S, gr, gn) = alpha_grad_xy(S, gn .* gr.ds .* gr.nx, gn .* gr.ds .* gr.ny)
"Displacements (x and y columns) of all outline nodes for the design change da."
function alpha_nodes(S, da)
    fr = 2:ncp(S)-1; dP = zeros(ncp(S), 2); dP[fr, 1] .= da .* S.E[fr, 1]; dP[fr, 2] .= da .* S.E[fr, 2]
    S.B * dP
end
"Length of each node's displacement for the design change da."
alpha_disp(S, da) = (Q = alpha_nodes(S, da); hypot.(Q[:, 1], Q[:, 2]))
"Value of a bound on the outline (qx, qy) of the curve S: a curvature bound reads minus the largest |curvature| near its station."
spline_bound_value(S, c, qx, qy, fs, ts) = c.kind === :curv ? -abs(local_kappa(S, c.f)[2]) : bound_value(c, qx, qy, fs, ts)
curv_name(S, u, kap) = @sprintf("radius of curvature at x/c %.4f %s", curve_point(S, u)[1], u < spline_le(S).u ? "lower" : "upper")
"One line on the curve: control points, the smallest radius of curvature and where, the leading edge."
function spline_state_line(S)
    um, km = kappa_max(S); le = spline_le(S); xm, ym = curve_point(S, um)
    @sprintf("curve: %d control points; smallest radius of curvature %.6f at x/c %.4f (%s, %s)%s; leading edge x %.2e y %+.5f",
        ncp(S), 1 / abs(km), xm, um < le.u ? "lower" : "upper", km > 0 ? "convex" : "concave", SP_RMIN > 0 ? @sprintf(" (bound %.6f)", SP_RMIN) : "", le.x, le.y)
end

"""The step direction of param=spline at the outline (px, py) of the curve S (the counterpart of free_direction): the steepest
descent in the metric (method=sqp: the quasi-Newton operator) of the drag at fixed lift ga, with the leading edge's chordwise position
held and every active bound held to first order (a bound is active when reached within the tolerance and its multiplier is positive).
`funcs`: the bounds on functionals of the flow (name, value, b, margin, ga). Returns the direction (design variables), the held names,
the bounds for the restoring pass, the offset that restores violated functional bounds, the maximum-thickness data."""
function spline_direction(S, px, py, gr, ga, a, funcs, F)
    nfr = length(ga); fr = 2:ncp(S)-1; Minv(v) = metric_solve(F, v)
    le = spline_le(S); D, k = basis_ders(S.U, S.p, ncp(S), le.u, 0)
    gcf = zeros(ncp(S)); for r in 0:S.p; j = k - S.p + r; gcf[j] = D[1, r+1] * S.E[j, 1]; end; gc = gcf[fr]   # the leading edge's x
    thm = max_thickness(px, py); gt = alpha_grad_normal(S, gr, thickness_gradient(thm, gr))
    atol = max(3e-5, 0.05 * a); reach = max(atol, 3 * a)
    cons = Any[(kind=:tmax, f=NaN, g=gt, d=Minv(gt), b=TMIN, name="maximum thickness")]
    for fst in low_stations(px, py, atol)
        gs_ = alpha_grad_normal(S, gr, thickness_gradient(thickness_at(px, py, fst), gr))
        push!(cons, (kind=:range, f=fst, g=gs_, d=Minv(gs_), b=RANGE_B, name=ENVT > 0 ? @sprintf("envelope at x/c %.3f", fst) : @sprintf("thickness at x/c %.3f", fst)))
    end
    for s_ in STATIONS
        th_ = thickness_at(px, py, s_.x); th_.t <= s_.b + reach || continue
        gs_ = alpha_grad_normal(S, gr, thickness_gradient(th_, gr)); push!(cons, (kind=:station, f=s_.x, g=gs_, d=Minv(gs_), b=s_.b, name=s_.name))
    end
    if AMIN > 0 && area_of(px, py) <= AMIN + reach
        ga_ = alpha_grad_normal(S, gr, ones(length(gr.x))); push!(cons, (kind=:area, f=NaN, g=ga_, d=Minv(ga_), b=AMIN, name="area"))
    end
    tolk = curv_band(a)
    if SP_RMIN > 0
        for (u, kap) in kappa_peaks(S, SP_KMAX - tolk)
            gk = -sign(kap) .* spline_kappa_grad(S, u)[fr]
            push!(cons, (kind=:curv, f=u, g=gk, d=Minv(gk), b=-SP_KMAX, name=curv_name(S, u, kap)))
        end
    end
    fs_, ts_ = range_values(px, py)
    names = ["chord"]; gs = [gc]; ds_ = [Minv(gc)]
    for c in cons
        tolc = c.kind === :curv ? tolk : atol
        spline_bound_value(S, c, px, py, fs_, ts_) <= c.b + tolc && (push!(names, c.name); push!(gs, c.g); push!(ds_, c.d))
    end
    offset = zeros(nfr); vio = Any[]
    for fc in funcs
        dF = Minv(fc.ga)
        fc.value <= fc.b + fc.margin && (push!(names, fc.name); push!(gs, fc.ga); push!(ds_, dF))
        fc.value < fc.b && !RESTJOINT && (offset .+= ((fc.b - fc.value) / dot(fc.ga, dF)) .* dF)   # a first-order return to the bound
        fc.value < fc.b && RESTJOINT && push!(vio, (s=fc.b - fc.value, g=fc.ga, d=dF))
    end
    if !isempty(vio)                                                                        # restjoint (6 Dec 2026): the joint return
        lam = [dot(vi.g, vj.d) for vi in vio, vj in vio] \ [v.s for v in vio]
        for (k, v) in enumerate(vio); offset .+= lam[k] .* v.d; end
    end
    if METHOD == "sqp"
        dg = sqp_apply_spline(ga, F); ds_ = [sqp_apply_spline(v, F) for v in gs]
    else
        dg = Minv(ga)
    end
    w1 = ones(nfr)
    p, beta = constrained_direction_multi(dg, ds_, ga, gs, w1)
    for _ in 1:8                                                                            # a bound with a negative multiplier is released
        keep = [k for k in eachindex(names) if k == 1 || beta[k] > 0]
        length(keep) == length(names) && break
        names, gs, ds_ = names[keep], gs[keep], ds_[keep]; p, beta = constrained_direction_multi(dg, ds_, ga, gs, w1)
    end
    (d=p, names=names, cons=cons, offset=offset, thm=thm)
end

"""The control points moved by the design change da, then scaled to unit chord and pushed back inside the bounds they have crossed
(each along its field; as retract_bounds, at most 16 passes). Returns the control points, the outline's nodes, the chord scale and
the number of passes."""
function spline_retract(S, da, gr, cons, F, px, py)
    cons = copy(cons); fr = 2:ncp(S)-1; Minv(v) = metric_solve(F, v)
    P = copy(S.P); P[fr, 1] .+= da .* S.E[fr, 1]; P[fr, 2] .+= da .* S.E[fr, 2]
    scale = 1.0; its = 0; qx = Float64[]; qy = Float64[]
    for k in 1:16
        P, sc = rescale_P(S, P); scale *= sc; its = k
        Sq = with_P(S, P); Q = S.B * P; qx = Q[:, 1]; qy = Q[:, 2]
        for fst in low_stations(qx, qy, -1e-10)                                             # range stations the step has crossed
            any(c -> c.kind === :range && abs(c.f - fst) < 0.06, cons) && continue
            g = alpha_grad_normal(S, gr, thickness_gradient(thickness_at(px, py, fst), gr))
            push!(cons, (kind=:range, f=fst, g=g, d=Minv(g), b=RANGE_B, name=ENVT > 0 ? @sprintf("envelope at x/c %.3f", fst) : @sprintf("thickness at x/c %.3f", fst)))
        end
        for s_ in STATIONS
            (thickness_at(qx, qy, s_.x).t < s_.b - 1e-10 && !any(c -> c.kind === :station && c.f == s_.x, cons)) || continue
            g = alpha_grad_normal(S, gr, thickness_gradient(thickness_at(px, py, s_.x), gr)); push!(cons, (kind=:station, f=s_.x, g=g, d=Minv(g), b=s_.b, name=s_.name))
        end
        if AMIN > 0 && area_of(qx, qy) < AMIN - 1e-10 && !any(c -> c.kind === :area, cons)
            g = alpha_grad_normal(S, gr, ones(length(gr.x))); push!(cons, (kind=:area, f=NaN, g=g, d=Minv(g), b=AMIN, name="area"))
        end
        if SP_RMIN > 0
            # (review of 30 Nov 2026) each curvature bound follows its peak on the trial curve, its gradient and field taken there: a
            # Newton step, the curvature being far from linear in the control points (with the start curve's gradient a 14 % excess
            # took 15 passes)
            for m in eachindex(cons)
                c = cons[m]; c.kind === :curv || continue
                u, kap = local_kappa(Sq, c.f); g = -sign(kap) .* spline_kappa_grad(Sq, u)[fr]
                cons[m] = (kind=:curv, f=u, g=g, d=Minv(g), b=c.b, name=c.name)
            end
            for (u, kap) in kappa_peaks(Sq, SP_KMAX * (1 + 1e-9))                         # curvature peaks the step has pushed over the bound
                any(c -> c.kind === :curv && abs(c.f - u) < 0.0015, cons) && continue
                g = -sign(kap) .* spline_kappa_grad(Sq, u)[fr]
                push!(cons, (kind=:curv, f=u, g=g, d=Minv(g), b=-SP_KMAX, name=curv_name(Sq, u, kap)))
            end
        end
        fs, ts = range_values(qx, qy)
        v = [c.b - spline_bound_value(Sq, c, qx, qy, fs, ts) for c in cons]                 # positive where a bound is crossed
        act = findall(m -> v[m] > tolv(cons[m]), eachindex(v))
        (isempty(act) && abs(sc - 1) < 1e-10) && break
        isempty(act) && continue
        G = [dot(cons[i].g, cons[j].d) for i in act, j in act]                              # gain of bound i per unit of field j
        c = pinv(G; rtol=1e-8) * v[act]
        for (m, j) in enumerate(act); P[fr, 1] .+= c[m] .* cons[j].d .* S.E[fr, 1]; P[fr, 2] .+= c[m] .* cons[j].d .* S.E[fr, 2]; end
    end
    # (review of 30 Nov 2026) the outline of the FINAL control points (the last pass may have corrected them after taking its outline),
    # and whether they lie inside every bound: when not, the trial is refused (SP_RETRACT_OK, read by the trial loop)
    P, sc = rescale_P(S, P); scale *= sc; Sq = with_P(S, P); Q = S.B * P; qx = Q[:, 1]; qy = Q[:, 2]
    fs, ts = range_values(qx, qy)
    viol = [cons[m].b - spline_bound_value(Sq, cons[m], qx, qy, fs, ts) for m in eachindex(cons)]
    SP_RETRACT_OK[] = all(m -> viol[m] <= 100 * tolv(cons[m]), eachindex(viol)) && !(SP_RMIN > 0 && !isempty(kappa_peaks(Sq, SP_KMAX * (1 + 1e-7))))
    P, qx, qy, scale, its
end
"Tolerance of a restored bound (curvature in units of the bound, thicknesses and area absolute)."
tolv(c) = c.kind === :curv ? 1e-9 * SP_KMAX : 1e-10

"(method=sqp) At the gradient of a new iteration: the pair of the step just made (the control points' change along their directions, the change of the design gradient) joins the memory."
function sqp_record_spline!(S, ga, F)
    old = SQP.last[]
    if old !== nothing && hasproperty(old, :P)
        fr = 2:ncp(S)-1
        s = (S.P[fr, 1] .- old.P[fr, 1]) .* S.E[fr, 1] .+ (S.P[fr, 2] .- old.P[fr, 2]) .* S.E[fr, 2]
        if maximum(abs, s) > 0
            y = ga .- old.ga; sy = dot(s, y)
            if sy > 1e-8 * norm(s) * norm(y)
                push!(SQP.S, s); push!(SQP.Y, y); length(SQP.S) > SQP_M && (popfirst!(SQP.S); popfirst!(SQP.Y))
                SQP.gamma[] = sy / dot(y, metric_solve(F, y))
                say(@sprintf("   quasi-Newton: pair %d of %d in memory (s.y %.3e, scale of the first approximation %.3e)", length(SQP.S), SQP_M, sy, SQP.gamma[]))
            else
                say(@sprintf("   quasi-Newton: the pair of the last step is skipped (s.y %.3e: no positive curvature along it)", sy))
            end
        end
    end
    SQP.last[] = (P=copy(S.P), ga=copy(ga)); nothing
end
"(method=sqp) H applied to a design gradient: the two-loop recursion with H0 = gamma M^-1."
function sqp_apply_spline(v, F)
    q = copy(v); K = length(SQP.S); al = zeros(K)
    for i in K:-1:1; al[i] = dot(SQP.S[i], q) / dot(SQP.S[i], SQP.Y[i]); q .-= al[i] .* SQP.Y[i]; end
    r = SQP.gamma[] .* metric_solve(F, q)
    for i in 1:K; be = dot(SQP.Y[i], r) / dot(SQP.S[i], SQP.Y[i]); r .+= SQP.S[i] .* (al[i] - be); end
    r
end

"""The start: the design curve fitted (to the spline of the key splinefrom, refitted with knots clustered at its leading edge, or to
the outline's nodes), the outline's node parameters, and the mesh nd with its surface nodes moved onto the curve."""
function spline_start(nd)
    ox, oy = outline_of(nd); t0 = time()
    # (review of 30 Nov 2026) the chord rescale scales the end control points about their mean, and the mesh keeps its trailing-edge
    # nodes: the two agree only when the trailing edge is sharp
    hypot(ox[1] - ox[end], oy[1] - oy[end]) < 1e-9 || error("param=spline needs a sharp trailing edge (the outline's end nodes are ", hypot(ox[1] - ox[end], oy[1] - oy[end]), " apart)")
    keep = get(kv, "splinekeep", "false") == "true"
    if haskey(kv, "splinefrom")
        f = kv["splinefrom"]; f = isabspath(f) ? f : joinpath(@__DIR__, f)
        r = deserialize(f); haskey(r, :spline) || error("splinefrom: ", f, " holds no spline (not a param=spline run)")
        xd, yd = spline_samples(SplineDesign(r.spline.p, r.spline.U, r.spline.P)); src = "the spline of " * kv["splinefrom"]
    else
        keep && error("splinekeep=true needs splinefrom=<iter_NN.jls>")
        xd, yd = dense_resample(ox, oy); src = "the start outline's nodes"
    end
    if keep                                                                                 # (key splinekeep) the stored curve itself
        r.spline.p == SP_DEG || error("splinekeep: the stored spline has degree ", r.spline.p, ", this run ", SP_DEG)
        S = SplineDesign(r.spline.p, copy(r.spline.U), copy(r.spline.P)); S.E = design_directions(S)
        dte = max(hypot(S.P[1, 1] - ox[1], S.P[1, 2] - oy[1]), hypot(S.P[end, 1] - ox[end], S.P[end, 2] - oy[end]))
        dte < 1e-7 || error(@sprintf("splinekeep: the start mesh's trailing-edge nodes lie %.2e chord from the stored curve's ends", dte))
        dfit = 0.0; src *= " kept as it is (splinekeep: its own knots and control points; design directions its current normals)"
    else
        S, dfit = spline_fit(xd, yd; p=SP_DEG, ends=((ox[1], oy[1]), (ox[end], oy[end])), SP_KW...)
    end
    set_params!(S, point_params(S, ox, oy))
    qx, qy = spline_nodes(S); vx = qx[2:end-1] .- ox[2:end-1]; vy = qy[2:end-1] .- oy[2:end-1]
    SPL[] = S
    kdesc = keep ? "the stored curve's own knots" : SP_KW.ncp > 0 && SP_KW.dropup > 0 ? @sprintf("knots of the %d-point layout, intervals growing by %.2f from the nose, with the upper surface's knot %d from the nose removed (sp_dropup): %d control points, one fewer on the upper surface", SP_KW.ncp, SP_KW.ratio, SP_KW.dropup, SP_KW.ncp - 1) :
        SP_KW.ncp > 0 ? @sprintf("knots for exactly %d control points, intervals growing by %.2f from the nose, the middle control point at the leading edge", SP_KW.ncp, SP_KW.ratio) :
        @sprintf("knots %.4f chord of arc apart within %.3f of the nose, growing by %.2f to %.3f", SP_KW.hnose, SP_KW.wnose, SP_KW.ratio, SP_KW.hmax)
    say(@sprintf("param=spline: a clamped B-spline of degree %d with %d control points (%d design variables; %s) fitted to %s: largest distance %.1e chord; the %d surface nodes moved onto it by at most %.1e chord (%.0f s)",
        S.p, ncp(S), ncp(S) - 2, kdesc, src, dfit, length(ox), maximum(hypot.(vx, vy); init=0.0), time() - t0))
    say("   ", spline_state_line(S), SP_RMIN > 0 ? @sprintf("; bound |curvature| <= %.3f (%s: radius %.6f)", SP_KMAX, SP_RLABEL, SP_RMIN) : "; no curvature bound (key rmin)")
    SP_L2 ? say("   metric: the L2 norm of the nodes' displacement (spmetric=l2): no low-pass, no cut-off") :
    say("   metric cut-off: ", SP_VARCUT ? @sprintf("%.4f + (%.3f - %.4f)(1 - exp(-(x/%.3f)^2)) chord: %.4f at the leading edge, %.3f at x/c 0.05, %.3f at 0.1, %.3f at 0.2, %.3f at 0.3",
        SP_CUTNOSE, cutoff, SP_CUTNOSE, SP_CUTX, spline_cut(0.0), spline_cut(0.05), spline_cut(0.1), spline_cut(0.2), spline_cut(0.3)) : @sprintf("%.3f chord everywhere", cutoff))
    nd2 = deform(nd, vx, vy)
    fq = folded_cells(nd2)                                                                  # (review of 30 Nov 2026) a clear refusal, not a failed trim
    fq.n > 0 && error(@sprintf("param=spline: moving the start mesh onto the curve folds %d cells (near x %.4f, y %.4f); build the mesh round this curve instead", fq.n, fq.at...))
    nd2
end
"The start from a stored iteration: its design curve when it has one (the mesh unchanged), else a curve fitted to its outline."
function spline_restart(r, nd)
    haskey(r, :spline) || return spline_start(nd)
    S = SplineDesign(r.spline.p, r.spline.U, copy(r.spline.P), copy(r.spline.E), Float64[], spzeros(0, 0)); set_params!(S, r.spline.u)
    SPL[] = S; say("param=spline: the design curve of the stored iteration (", ncp(S), " control points)"); say("   ", spline_state_line(S))
    nd
end
"The record of the design curve kept with every iteration."
spline_record() = (S = SPL[]; (p=S.p, U=copy(S.U), P=copy(S.P), E=copy(S.E), u=copy(S.u), rmin=SP_RMIN))

"""(key fdcheck) At the start: the normal projection of the x and y sensitivities against the default mode's normal sensitivities; the
design gradient of the drag at fixed lift and of C_m against central finite differences of the trimmed flow (the chord iteration on the
start's factorisation, the lift held) at n control points (the one nearest the leading edge, then x/c 0.05, 0.3, 0.6 upper and 0.05,
0.3 lower), step fdh; the geometric functionals' design gradients (maximum thickness, thickness at x/c 0.05 and 0.5, area, the leading
edge's x, the curvature at its peak) against finite differences."""
function spline_fdcheck(L, x, alpha)
    S = SPL[]; fr = 2:ncp(S)-1; px, py = outline_of(L.nodes); t0 = time()
    gr = gradients(L, x; moment=CM_ON, xy=true); tg = time() - t0
    t1 = time(); grn = gradients(L, x; moment=CM_ON)
    gxy = gr.sD .- (gr.dDa / gr.dLa) .* gr.sL; gnn = grn.sD .- (grn.dDa / grn.dLa) .* grn.sL
    say(@sprintf("fdcheck: x and y sensitivities in %.0f s, the default normal ones in %.0f s; drag at fixed lift, normal sensitivity per unit length: largest difference %.2e of the largest (%.3e)",
        tg, time() - t1, maximum(abs, gxy .- gnn) / maximum(abs, gnn), maximum(abs, gnn)))
    ga = alpha_grad_xy(S, gr.gxD .- (gr.dDa / gr.dLa) .* gr.gxL, gr.gyD .- (gr.dDa / gr.dLa) .* gr.gyL)
    gm = CM_ON ? alpha_grad_xy(S, gr.gxM .- (gr.dMa / gr.dLa) .* gr.gxL, gr.gyM .- (gr.dMa / gr.dLa) .* gr.gyL) : zeros(length(ga))
    le = spline_le(S); xi = [sum(S.U[j+1:j+S.p]) / S.p for j in 1:ncp(S)]; cx = [curve_point(S, v)[1] for v in xi]
    pick = Int[fr[argmin([abs(xi[j] - le.u) for j in fr])]]
    for (xt, up) in ((0.05, true), (0.3, true), (0.6, true), (0.05, false), (0.3, false))
        cand = [j for j in fr if (up ? xi[j] > le.u : xi[j] < le.u)]; push!(pick, cand[argmin(abs.(cx[cand] .- xt))])
    end
    pick = unique(pick)[1:min(end, Int(num("fdcheck", 6)))]; h = num("fdh", 1e-4)
    haskey(kv, "fdpick") && (pick = parse.(Int, split(kv["fdpick"], ',')))               # (key fdpick) the control points to check, by number
    # the same design gradient from the default mode's normal sensitivities, and from the normal part of the x and y ones (the
    # difference of the latter from ga is the nodes' tangential motion's share)
    gan = alpha_grad_normal(S, grn, gnn); gaxn = alpha_grad_normal(S, gr, gxy)
    for j in pick
        tj = time()
        vals = map((h, -h)) do e
            P = copy(S.P); P[j, 1] += e * S.E[j, 1]; P[j, 2] += e * S.E[j, 2]; Q = S.B * P
            ndq = deform(L.nodes, Q[2:end-1, 1] .- px[2:end-1], Q[2:end-1, 2] .- py[2:end-1])
            res = bordered_solve(L, ndq, x, alpha, gr.Fl, gr.Ga, gr.gl, gr.cla)
            res === nothing && error("fdcheck: the chord iteration did not converge (control point $j, step $e)")
            Lq, xq, clq, cdq, _ = res; cmq = CM_ON ? (v = cm_total(Lq, xq); setq!(Lq, xq); v) : NaN
            (cdq, cmq, clq, worst(Lq, xq))
        end
        fdd = (vals[1][1] - vals[2][1]) / (2h); fdm = (vals[1][2] - vals[2][2]) / (2h)
        say(@sprintf("fdcheck: control point %2d (x/c %.4f %s): dC_D/dalpha adjoint %+.6e, finite difference %+.6e, ratio %.5f (from the normal sensitivities %.5f, from the normal part of the x and y ones %.5f)%s; C_L %.10f %.10f, residuals %.1e %.1e (%.0f s)",
            j, cx[j], xi[j] < le.u ? "lower" : "upper", ga[j-1], fdd, ga[j-1] / fdd, gan[j-1] / fdd, gaxn[j-1] / fdd,
            CM_ON ? @sprintf("; dC_m/dalpha adjoint %+.6e, finite difference %+.6e, ratio %.5f", gm[j-1], fdm, gm[j-1] / fdm) : "",
            vals[1][3], vals[2][3], vals[1][4], vals[2][4], time() - tj))
    end
    setq!(L, x)
    # geometric functionals (no flow)
    fns = Any[("maximum thickness", (qx, qy, Sq) -> max_thickness(qx, qy).t, alpha_grad_normal(S, gr, thickness_gradient(max_thickness(px, py), gr))),
              ("thickness at x/c 0.05", (qx, qy, Sq) -> thickness_at(qx, qy, 0.05).t, alpha_grad_normal(S, gr, thickness_gradient(thickness_at(px, py, 0.05), gr))),
              ("thickness at x/c 0.5", (qx, qy, Sq) -> thickness_at(qx, qy, 0.5).t, alpha_grad_normal(S, gr, thickness_gradient(thickness_at(px, py, 0.5), gr))),
              ("area", (qx, qy, Sq) -> area_of(qx, qy), alpha_grad_normal(S, gr, ones(length(gr.x))))]
    let (D, k) = basis_ders(S.U, S.p, ncp(S), le.u, 0), gcf = zeros(ncp(S))
        for r in 0:S.p; gcf[k-S.p+r] = D[1, r+1] * S.E[k-S.p+r, 1]; end
        push!(fns, ("leading edge x", (qx, qy, Sq) -> spline_le(Sq).x, gcf[fr]))
    end
    um, km = kappa_max(S); push!(fns, (@sprintf("curvature at u %.5f", um), (qx, qy, Sq) -> spline_kappa(Sq, um), spline_kappa_grad(S, um)[fr]))
    hg = 1e-6
    for (nm, f, gq) in fns
        js = sort(fr[sortperm(abs.(gq); rev=true)[1:3]])
        out = map(js) do j
            vals = map((hg, -hg)) do e
                P = copy(S.P); P[j, 1] += e * S.E[j, 1]; P[j, 2] += e * S.E[j, 2]; Q = S.B * P; f(Q[:, 1], Q[:, 2], with_P(S, P))
            end
            @sprintf("cp %d: %+.4e / %+.4e", j, gq[j-1], (vals[1] - vals[2]) / (2hg))
        end
        say("fdcheck: ", nm, " (largest three entries, chain rule / finite difference): ", join(out, "; "))
    end
end
