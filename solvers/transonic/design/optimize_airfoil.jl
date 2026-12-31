# Stage 21 (development notes sections 111 to 113): drag minimisation of an airfoil at a fixed lift coefficient, with the discrete adjoint
# of stage 20 and the smooth-displacement-field step of design_smooth.jl.
# THE PROBLEM (inputs, 21 Nov 2026):  minimise C_D  at  C_L = cl,  Mach number = mach,  chord = 1,
#     maximum thickness >= tmin   (a LOWER bound on the largest thickness of the section; default: the start's own),
#     thickness >= tlocal everywhere from x/c = xfrom to x/c = xto   (default 1 % of chord from 10 % to 95 % of chord; the
#     trailing-edge region behind xto and the nose ahead of xfrom are free).
#   cl (0.5), mach (the job's; another value is reached from the job's state by continuation, steps `dmach` 0.02, at the job's
#   Reynolds number; or start from a job marched at that Mach number), tmin, tlocal (0.01), xfrom (0.10), xto (0.95).
#   <flux env> julia --startup-file=no --threads=8 --project=src optimize_airfoil.jl <results/job> [key=value ...]
# keys: tag (opt_a), level (2: the job's mesh coarsened once, 49k cells for the standard NACA 0012 jobs), cl (0.5), iters (40),
#       a0 (1e-3: first trial of the largest displacement of a step, chords), amax (4e-3), amin (2e-5: stop below it),
#       cutoff (0.5), order (3), atten (0.03), components (x,y,n), thickness (older name of tmin),
#       start (an iter_NN.jls of opt/<tag>/ whose outline, state and incidence to start from; otherwise the job's),
#       stop (the run ends when C_D fell by less than this, relatively, over three iterations: 2e-5)
#
# The design is the airfoil's outline: the surface nodes of the working mesh. One iteration:
#   1. gradient at the current trimmed flow: two adjoint solves (C_L, C_D); the node sensitivities to a normal displacement
#      (as shape_run.jl); the total derivatives with respect to the incidence. The gradient of drag AT FIXED LIFT is
#      g = g_D - (dC_D/dalpha)/(dC_L/dalpha) g_L: the incidence, not the shape, restores the lift;
#   2. step: g and the gradients of the geometric constraints (the chordwise position of the leading edge, always; the maximum
#      thickness and the thickness between xfrom and xto, each only while it sits on its bound and the descent would cross it) are turned into
#      smooth displacement fields along the whole contour (contour_lowpass: a horizontal, a vertical and
#      a normal field, periods below `cutoff` chord of arc length removed), and the step is the steepest descent with the two
#      constraints held to first order (constrained_direction_multi). Only the two nodes beside the trailing-edge point are held;
#   3. the new outline: the old one moved along its normals by the step, then RESCALED about the trailing edge so that the chord
#      is one again and, where a thickness bound has been crossed, pushed back onto it along that bound's smooth thickness field
#      (to 1e-10; the first-order constraints of step 2 make these corrections second order);
#   4. the mesh FOLLOWS the outline: every mesh line moves rigidly with its surface node, the displacement fading over half a
#      chord along the line (as shape_run.jl and design_step.jl). The flow and the incidence are then solved together for
#      C_L = target: chord iterations of the bordered system [J G_alpha; dC_L/dq dC_L/dalpha] with the factorisation of the
#      last accepted design, falling back to the direct Newton iteration with a separate trim if they do not converge;
#   5. line search on the trimmed drag: accept a sufficient decrease, otherwise shorten the step.
# (The first version rebuilt the mesh round every outline with the campaign's generator. Newton from the old state on a rebuilt
# mesh stalled, 7e-6 of cold after 13 steps, because the generator slides the surface nodes along the surface; kept in
# opt/opt_a_remesh_attempt. The start mesh is still rebuilt once from the job's outline, and the result is checked afterwards
# on meshes rebuilt round the start and the final outline.)
# Everything is written per iteration to opt/<tag>/ (outline, mesh nodes, incidence, loads, state) and to history.csv.
# buffet=on (opt_buffet.jl, 23 Nov 2026): a bound on the growth rate of the buffet mode at the design incidence plus a margin.
# Its eigenvalue tools (../unsteady/mode_sens.jl) include exact_lin.jl themselves, so they are loaded in its place.
BUFFET_ON = any(a -> startswith(a, "buffet=") && a != "buffet=off", ARGS)
BUFFET_ON ? include(joinpath(@__DIR__, "..", "unsteady", "mode_sens.jl")) : include(joinpath(@__DIR__, "..", "exact", "exact_lin.jl"))
include(joinpath(@__DIR__, "..", "exact", "design_smooth.jl"))
jobdir = joinpath(CAMPAIGN, ARGS[1]); kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
num(k, d) = parse(Float64, get(kv, k, string(d)))
tag = get(kv, "tag", "opt_a"); level = Int(num("level", 2)); CLT = num("cl", 0.5); iters = Int(num("iters", 40))
a0 = num("a0", 1e-3); amax = num("amax", 4e-3); amin = num("amin", 2e-5)
cutoff = num("cutoff", 0.5); order = Int(num("order", 3)); atten = num("atten", 0.03); comps = Tuple(Symbol.(split(get(kv, "components", "x,y,n"), ',')))
stoprel = num("stop", 2e-5); DECAY = 0.5
# fallback=true: a trial whose chord iteration fails is solved by the direct Newton iteration with a stepwise trim. Off by default:
# on this case that path took more than ten minutes a trial and did not converge (2e-5 of cold after 13 steps), where a shorter
# step costs ten seconds.
FALLBACK = get(kv, "fallback", "false") == "true"
# mode=free (default): smooth displacement fields along the contour, the maximum thickness and the chord held. mode=camber: the
# whole thickness distribution is kept and the mean line is designed (see the camber section below).
MODE = get(kv, "mode", "free"); MODE in ("free", "camber") || error("mode must be free or camber")
# the thickness bounds (free mode): the thickness is not below TLOC anywhere between the stations XA and XB (fractions of chord;
# keys tlocal, xfrom, xto; the older keys t95 and x95 are other names of tlocal and xto); the maximum thickness is not below
# TMIN (set at the start, below: the key tmin, or the start's own maximum thickness)
XA = num("xfrom", 0.10); XB = haskey(kv, "xto") ? num("xto", 0.95) : num("x95", 0.95); TLOC = haskey(kv, "tlocal") ? num("tlocal", 0.01) : num("t95", 0.01); TMIN = NaN
(0 <= XA < XB < 0.995 && 0 <= TLOC < 0.2) || error("xfrom and xto must satisfy 0 <= xfrom < xto < 0.995 (xfrom = 0 only with the envelope), and tlocal must lie between 0 and 0.2")
# envelope=<tref>:<frac> (28 Nov 2026; the user: "Implement the continuous thickness envelope and an area constraint"): between XA
# and XB the thickness is not below frac times the thickness of the symmetric NACA 4-digit section of thickness tref (closed
# trailing edge, coefficient -0.1036), t(x) >= frac t_NACA(tref, x), in place of the constant tlocal. It is held as the margin
# t - frac t_NACA >= 0 at the stations where the margin has a local minimum (low_stations), exactly as the constant floor was.
# Off by default (the constant floor, unchanged).
ENVT = 0.0; ENVF = 0.0
if haskey(kv, "envelope")
    envp_ = split(kv["envelope"], ':'); length(envp_) == 2 || error("envelope=<tref>:<frac>, for example envelope=0.12:0.9")
    ENVT = parse(Float64, envp_[1]); ENVF = parse(Float64, envp_[2])
    (0 < ENVT < 0.4 && 0 < ENVF <= 1.5) || error("envelope=<tref>:<frac> needs 0 < tref < 0.4 and 0 < frac <= 1.5")
end
# noseenv=<tnose>:<xb> (30 Nov 2026, development notes section 117; the user on the fifteenth form's nose: "There seems to be a sharp change in
# some criterion that creates like a bulge ... revise how the curvature or other criteria evolve from the nose aft"): near the nose the
# envelope becomes the NACA section of thickness tnose and blends smoothly into the envelope aft,
#   floor(x) = b(x) + (t_NACA(tnose, x) - b(x)) exp(-(x/xb)^2),   b(x) = frac t_NACA(tref, x),
# so the thickness floor behind the nose agrees with a radius bound rmin=naca:<tnose> (the fifteenth form held the tip at the NACA 0009
# radius while the floor just behind it was NACA 0006's; the optimiser then thinned the forebody behind a tip it could not sharpen: a
# bulb on a neck). Needs the envelope. Off by default (the envelope unchanged).
NOSET = 0.0; NOSEX = 0.0
if haskey(kv, "noseenv")
    nsp_ = split(kv["noseenv"], ':'); length(nsp_) == 2 || error("noseenv=<tnose>:<xb>, for example noseenv=0.09:0.1")
    NOSET = parse(Float64, nsp_[1]); NOSEX = parse(Float64, nsp_[2])
    (ENVT > 0 && 0 < NOSET < 0.4 && 0 < NOSEX <= 0.5) || error("noseenv=<tnose>:<xb> needs the envelope (key envelope), 0 < tnose < 0.4 and 0 < xb <= 0.5")
end
# refairfoil=<naca:t | coordinates file> (1 Dec 2026, opt-in; the user: "Let the user define a reference airfoil to act as a provider of
# the minimum nose radius and thickness distribution and remove any curvature growth schedule. Use NACA 0006 for this reference in the
# runs"): between xfrom and xto the thickness is not below the reference's own (the envelope with frac 1 and the reference's
# distribution), and with param=spline the radius of curvature is not below the reference's leading-edge radius (opt_spline.jl,
# SP_RMIN). naca:<t> is the symmetric 4-digit section of thickness t (closed edge; leading-edge radius 1.1019 t^2). A file is read in
# Selig order or as the upper then the lower surface from the leading edge (x/c, y/c); it is put on unit chord (leading edge = smallest
# x, trailing edge = the mean of the end points, the chord turned onto the x axis), and its thickness is measured as the optimiser
# measures a design's (range_thickness: vertical, at the same fraction of the chord). Replaces envelope, noseenv and rmin (an error if
# given with them). Off by default.
"The points of a coordinates file (lines of two numbers), ordered lower trailing edge -> nose -> upper trailing edge, on unit chord."
function ref_outline(file)
    L_ = [split(l) for l in readlines(isabspath(file) ? file : joinpath(@__DIR__, file)) if occursin(r"^\s*[-+0-9.]", l)]
    x_ = [parse(Float64, a[1]) for a in L_]; y_ = [parse(Float64, a[2]) for a in L_]
    if x_[1] < 0.5                                                       # upper LE -> TE, then lower LE -> TE
        k_ = findfirst(i -> x_[i] < x_[i-1] - 0.5, 2:length(x_)) + 1
        x_, y_ = vcat(reverse(x_[k_:end]), x_[2:k_-1]), vcat(reverse(y_[k_:end]), y_[2:k_-1])
    end
    y_[2] > y_[end-1] && (reverse!(x_); reverse!(y_))                    # lower trailing edge first
    kl = argmin(x_); xt, yt = (x_[1] + x_[end]) / 2, (y_[1] + y_[end]) / 2; th = atan(yt - y_[kl], xt - x_[kl]); c_ = hypot(xt - x_[kl], yt - y_[kl])
    X = ((x_ .- x_[kl]) .* cos(th) .+ (y_ .- y_[kl]) .* sin(th)) ./ c_; Y = (-(x_ .- x_[kl]) .* sin(th) .+ (y_ .- y_[kl]) .* cos(th)) ./ c_
    X, Y
end
"Linear interpolation of the table (xs ascending, ys) at x, clamped to its ends."
lin_at(xs, ys, x) = (q = clamp(searchsortedlast(xs, x), 1, length(xs) - 1); w = (x - xs[q]) / (xs[q+1] - xs[q]); ys[q] + w * (ys[q+1] - ys[q]))
# (1 Dec 2026; the user: "Let the user select three airfoils as reference, one for the nose radius (in our case NACA 0012), one for the
# minimum thickness (we will use NACA 0009 from now on) and the seed (we keep NACA 0018)") thickref=<naca:t | file>: the thickness floor
# alone (as refairfoil's, without the radius); noseref=<naca:t | file> (param=spline, opt_spline.jl): the smallest radius of curvature
# = that airfoil's leading-edge radius; the seed is the start job's outline (the chain's march of the seed file). thickref and
# refairfoil exclude each other; noseref and rmin exclude each other; noseref (or rmin) replaces refairfoil's radius.
haskey(kv, "thickref") && haskey(kv, "refairfoil") && error("thickref and refairfoil both give the thickness floor: give one of them")
haskey(kv, "noseref") && haskey(kv, "rmin") && error("noseref and rmin both give the smallest radius of curvature: give one of them")
REFAF = get(kv, "thickref", get(kv, "refairfoil", "")); REF_TX = Float64[]; REF_TT = Float64[]
if !isempty(REFAF)
    any(k -> haskey(kv, k), ("envelope", "noseenv")) && error("refairfoil/thickref replace envelope and noseenv: give only one of them")
    # (1 Dec 2026, after k19; the user: "The nose radius is becoming very small even when the thickness is large, we should follow the
    # opposite strategy") rmin may now be given WITH refairfoil: it then replaces the reference's leading-edge radius as the smallest
    # radius of curvature (param=spline), the reference still giving the thickness floor. Without rmin nothing changes.
    ENVF = 1.0
    if startswith(REFAF, "naca:")
        ENVT = parse(Float64, REFAF[6:end]); (0 < ENVT < 0.4) || error("refairfoil=naca:<t> needs 0 < t < 0.4")
    else
        rx_, ry_ = ref_outline(REFAF); k_ = argmin(rx_)
        xu_, yu_, xl_, yl_ = rx_[k_:end], ry_[k_:end], rx_[1:k_], ry_[1:k_]; pu_ = sortperm(xu_); pl_ = sortperm(xl_)
        REF_TX = collect(range(0.0, 1.0; length=4001))
        REF_TT = [lin_at(xu_[pu_], yu_[pu_], f) - lin_at(xl_[pl_], yl_[pl_], f) for f in REF_TX]
        ENVT = maximum(REF_TT)                                           # nonzero: the envelope's machinery is on
    end
end
# xfrom = 0 (30 Nov 2026, the user: the envelope "from the nose, at 0% of the chord"): allowed with the envelope only (a constant floor
# cannot hold at the nose, where the thickness is zero); range_thickness then drops the station x = 0 (see there)
XA == 0 && ENVT == 0 && error("xfrom = 0 needs the envelope (envelope=<tref>:<frac>): the constant floor tlocal cannot hold at the nose")
RANGE_B = ENVT > 0 ? 0.0 : TLOC                              # the bound of the range's held quantity (range_values): the margin's zero, or the floor
RANGE_LABEL = ENVT > 0 ? "smallest margin over the envelope" : "smallest thickness of the range"
# the further bounds and the step options (opt_constraints.jl explains each key); the bounds that refer to the seed are set at the start
XLE = num("xle", 0.005); XM = num("xm", 0.25); STATIONS = NamedTuple[]; AMIN = 0.0
CM_ON = haskey(kv, "cmmin"); CMMIN = -Inf; CMTOL = num("cmtol", 1e-4); CMACT = num("cmact", 5e-4)
CLMAX_ON = haskey(kv, "clmax"); CLMAX_MIN = -Inf; STALL_RE = NaN; STALL_NCRIT = num("stall_ncrit", 9.0); JXW = Int(num("jxworkers", 4))
CLMAX_TOL = num("clmaxtol", 0.005); CLMAX_ACT = num("clmaxact", 0.02); CLMAX_NEAR = num("clmaxnear", 0.06); CLMAX_EVERY = Int(num("clmaxevery", 5))
# (2 Dec 2026, development notes section 117; the user: "Add valarezo and implement the plan for leading edge stall sensitivity"; param=spline
# only; opt-in, defaults unchanged) LEADING-EDGE STALL:
#   pdr=<naca:t | coordinates file | seed | value>: the pressure-difference-rule lift (Valarezo and Chin 1994: the inviscid lift where
#     Cp_TE - Cp_min reaches pdrdcp, jx_worker.jl pdr_of) not below that of the reference (computed at the start by the same method) or
#     the value; pdrdcp (13.5: the middle of the 13-14 quoted for chord Reynolds numbers of 6e6 and above at low Mach), pdract (0.03:
#     the bound joins the direction within this margin), pdrtol (0.002, trials), pdrh (1e-3 chord, the derivatives' step), pdra0/pdra1/
#     pdrda (0, 24, 1 deg: the bracket of the incidence); the value is read for the design and every trial, its derivatives near the bound;
#   sharpref=<naca:t | file> or dymin=<chord fraction>: the leading-edge sharpness (opt_constraints.jl le_sharpness: DATCOM's dy on the
#     thickness form) not below the reference's or the value; dyact (1e-3), dytol (2e-5); without either the value is still logged when
#     pdr is on.
PDR_ON = haskey(kv, "pdr"); PDR_MIN = -Inf; PDR_DCP = num("pdrdcp", 13.5); PDR_ACT = num("pdract", 0.03); PDR_TOL = num("pdrtol", 0.002)
PDR_H = num("pdrh", 1e-3); PDR_A0 = num("pdra0", 0.0); PDR_A1 = num("pdra1", 24.0); PDR_DA = num("pdrda", 1.0)
SHARP_ON = haskey(kv, "sharpref") || haskey(kv, "dymin"); DY_MIN = -Inf; DY_ACT = num("dyact", 1e-3); DY_TOL = num("dytol", 2e-5)
PDNOW = Ref(NaN); PD_SLOPE = Ref(0.0); DYNOW = Ref(NaN); DY_SLOPE = Ref(0.0)
(PDR_ON || SHARP_ON) && get(kv, "param", "") != "spline" && error("pdr, sharpref and dymin need param=spline")
# (1 Dec 2026, development notes section 117, after k19; both opt-in, defaults unchanged) clmaxspike=<tol>: the JXfoil workers drop a converged
# point standing more than tol above both neighbours (jx_worker.jl despike); clmaxbase=batch (param=spline): the outline's own polar
# is run in the same batch and window as the derivative polars and is both the base of the differences and the bound's value
CLMAX_SPIKE = num("clmaxspike", 0.0); CLMAX_BATCH = get(kv, "clmaxbase", "refresh") == "batch"
# clmaxwin=<a0>:<a1> (opt-in, after k19b): every polar on the same incidences a0, a0+1, ..., a1 (deg), instead of a window that follows
# the last stall incidence: k19b's outline at iteration 1 read 1.6374 on 17-22 deg and 1.630 on 18-23 deg (the sweep's first incidence
# anchors the coupled solution), so the base and its trials, read on different windows, differed by 0.007 for no change of shape
CLMAX_WIN = haskey(kv, "clmaxwin") ? parse.(Float64, split(kv["clmaxwin"], ':')) : Float64[]
isempty(CLMAX_WIN) || (length(CLMAX_WIN) == 2 && CLMAX_WIN[1] < CLMAX_WIN[2]) || error("clmaxwin=<a0>:<a1> with a0 < a1")
# (2 Dec 2026, development notes section 117; the user: "Commit and implement 2"; all opt-in, defaults unchanged) clmaxrobust=true: every
# maximum-lift reading (the design's and the trials') is the robust one of jx_robust.jl (symmetric outlier rejection with tolerance
# clmaxrtol, 0.02, then a least-squares quadratic through up to clmaxfit, 5, points about the largest) instead of the 3-point vertex;
# clmaxgrad=dual (needs clmaxrobust): its derivatives by JXfoil dual restarts in one request instead of one polar per design variable,
# refused where a fitted point is fragile (then the differences as before); pdrgrad=dual: the pressure difference rule's
# derivatives by one inviscid dual solve instead of one rule evaluation per design variable. Both dual keys need the JXfoil of the
# branch jxfoil-dual-derivatives (environment JXFOIL_PROJECT, else the repository's third_party/JXfoil).
CLMAX_ROBUST = get(kv, "clmaxrobust", "false") == "true"; CLMAX_RTOL = num("clmaxrtol", 0.02); CLMAX_FIT = Int(num("clmaxfit", 5))
CLMAX_GRAD_DUAL = get(kv, "clmaxgrad", "fd") == "dual"; PDR_GRAD_DUAL = get(kv, "pdrgrad", "fd") == "dual"
CLMAX_GRAD_DUAL && !CLMAX_ROBUST && error("clmaxgrad=dual needs clmaxrobust=true")
(CLMAX_GRAD_DUAL || PDR_GRAD_DUAL) && get(kv, "param", "") != "spline" && error("clmaxgrad=dual and pdrgrad=dual need param=spline")
# (2 Dec 2026, development notes section 117; the user: "Built it and use the same parameters and operating conditions as the paper")
# sep=<chimax>: the off-design separation constraint of Abdul-Kaiyoom, Yildirim, Gray and Martins (J. Aircraft 2024): at the
# low-speed point of fixed lift sepcl (1.15), Reynolds number sepre (6.1e6), the area-averaged separation sensor of the upper
# surface (jx_separation.jl: JXfoil, Ncrit sepncrit (1: transition at the nose, for the paper's fully turbulent SA; JXfoil's
# viscous path is incompressible, the paper's M 0.35 enters at fixed lift to Prandtl-Glauert order), smooth sign of the skin
# friction with sepeps (1e-4)) is at most chimax (the paper: 0.10); its gradient at fixed lift by one dual request (one-sided
# differences of sepd readings if refused); in the step when within sepact (0.02) of the bound; a trial may exceed the bound by
# septol (0.002). Needs param=spline and the JXfoil of branch jxfoil-dual-derivatives.
SEP_ON = haskey(kv, "sep"); SEP_MAX = SEP_ON ? num("sep", 0.10) : Inf; SEP_CL = num("sepcl", 1.15); SEP_RE = num("sepre", 6.1e6)
SEP_NCRIT = num("sepncrit", 1.0); SEP_EPS = num("sepeps", 1e-4); SEP_ACT = num("sepact", 0.02); SEP_TOL = num("septol", 0.002); SEP_H = num("seph", 1e-3)
SEPNOW = Ref(NaN); SEP_SLOPE = Ref(0.0)
SEP_ON && get(kv, "param", "") != "spline" && error("sep needs param=spline")
# (2 Dec 2026, development notes section 117; the user, designing tail surfaces: "design for maximum control power ... preserve the Cl with
# control surface deflected (+-30 degrees) ... consider positive and negative stall ... Obtain the max and min Cls with control
# deflected for the seed airfoil and take the target Cls and separation lengths based on those cases") ctrl=<hinge x/c>:<delta>,...
# (deg, positive trailing edge down), e.g. ctrl=0.70:30,-30: for each deflection, at the low-speed point (JXfoil, incompressible,
# Reynolds number ctrlre 6e6, Ncrit ctrlncrit 9) and the target lift, the suction side's separation measure (ctrlkind: length =
# the smooth separated arc length, or fraction; smooth sign of cf with ctrleps 1e-4) may not exceed the limit. Targets and limits
# from the starting outline (the seed as run): its polar with the control deflected, the robust extreme lift, target = ctrlfactor
# (0.975) x extreme, limit = its measure there; ctrlcl=<cl1>,<cl2>,... and ctrlsep=<L1>,<L2>,... override them. In the step when
# within ctrlact (0.01) of the limit; a trial may exceed it by ctrltol (0.002). Gradients by dual requests (one-sided differences of
# readings with step ctrlh if refused). Needs param=spline and the JXfoil of branch jxfoil-dual-derivatives (JXFOIL_PROJECT).
CTRL_ON = haskey(kv, "ctrl"); CTRL_HINGE = CTRL_ON ? parse(Float64, split(kv["ctrl"], ':')[1]) : NaN
CTRL_DELTAS = CTRL_ON ? parse.(Float64, split(split(kv["ctrl"], ':')[2], ',')) : Float64[]
CTRL_RE = num("ctrlre", 6e6); CTRL_NCRIT = num("ctrlncrit", 9.0); CTRL_EPS = num("ctrleps", 1e-4); CTRL_FACTOR = num("ctrlfactor", 0.975)
CTRL_KIND = get(kv, "ctrlkind", "length"); CTRL_ACT = num("ctrlact", 0.01); CTRL_TOL = num("ctrltol", 0.002); CTRL_H = num("ctrlh", 1e-3)
CTRL = NamedTuple[]
CTRL_ON && get(kv, "param", "") != "spline" && error("ctrl needs param=spline")
CTRL_ON && (CTRL_KIND in ("length", "fraction") || error("ctrlkind=length or fraction"))
# The outline sent to JXfoil for these readings (key ctrln, default 80): the design curve at fixed parameters, ctrln intervals per
# surface cosine-spaced in x/c (spline_core.jl jx_params, fixed from the start curve; linear in the control points, so the directions
# are exact); ctrln=0 sends the mesh's surface nodes. On the tail seed the 577 nodes of the 49k level (clustered for the RANS mesh)
# made JXfoil multi-branched and noisy near the extreme lift with the flap deflected (scatter 2-6e-4 in the separated length, fixed
# lift unreachable), the 161-node outline smooth (scatter about 5e-5; dual gradient within 2 % of Float64-mode scans).
CTRL_N = Int(num("ctrln", 80)); JXU = Ref(Float64[])
# (2 Dec 2026, t83 Amendment 3; the user chose "Add a leading-edge stall rule") ctrlpdr=<dcrit> (opt-in): for each deflection
# also the pressure difference rule of Valarezo and Chin on the flapped section (jx_separation.jl ctrl_pdr: the inviscid lift
# where Cp at the trailing edge minus the lowest suction-side Cp ahead of x/c ctrlpdrx (0.3) reaches dcrit) may not fall below
# the start outline's (or ctrlpdrref=<v1>,<v2>); in the step within ctrlpdract (0.02) of the bound, a trial may fall below it by
# ctrlpdrtol (0.005). Why: the separated-length constraint missed the abrupt leading-edge stall of the thinner t83 ramp designs.
CTRL_PDR = num("ctrlpdr", 0.0); CTRL_PDRX = num("ctrlpdrx", 0.3); CTRL_PDRACT = num("ctrlpdract", 0.02); CTRL_PDRTOL = num("ctrlpdrtol", 0.005)
# ctrlrestore, ctrlrestfrac (3 Dec 2026, opt-in; default false: unchanged; KS 117, rcl.sh). The RANS-corrected control power raises the
# control-power targets above the current design's readings, so a leg starts with the leading-edge rule (or the separated length)
# violated; its trials carry their share of the first-order return, but the line search accepted only a drag decrease and leg rcl_1
# stopped at once ("no acceptable step down to the smallest size", five trials each raising the drag). ctrlrestore=true: while a
# control-power bound is violated, every trial's control power is read whatever its drag, and the trial is accepted when each
# violated bound moves by at least ctrlrestfrac (0.5) of its share min(1, a / offmax) of the return and no bound is broken; such a
# step is handled as a cmrestore step (trust radius kept or doubled, ignored by the stopping rule while among the last three).
CTRLRESTORE = get(kv, "ctrlrestore", "false") == "true"; CTRLRESTFRAC = num("ctrlrestfrac", 0.5)
get(kv, "ctrlrestore", "false") in ("true", "false") || error("ctrlrestore must be true or false")
(CTRLRESTORE && !haskey(kv, "ctrl")) && error("ctrlrestore needs ctrl")
# restjoint (6 Dec 2026, opt-in; default false: unchanged; KS 117, rcl run 4 leg 1). The restoring displacement of violated flow bounds
# was the SUM of each bound's own first-order return; with two violated bounds whose gradients oppose (the leading-edge rules at +30
# and -30 deg: cosine -0.59 in control-point space, more opposed in the l2 node metric) the sum returns only part of each shortfall
# (27 % and 53 % to first order on rcl_1's start, measured in JXfoil, pdr_fd_check.jl, with the rule linear within 5 % along it), and
# the ctrlrestore test (half of the share) could never pass. restjoint=true: the joint first-order return, the least-norm displacement
# in the step's metric that meets every violated bound's linearisation at once (Gram system of the violated gradients; one violated
# bound: identical to the sum). The trial's predicted change of a control-power bound then includes the return's share.
RESTJOINT = get(kv, "restjoint", "false") == "true"
get(kv, "restjoint", "false") in ("true", "false") || error("restjoint must be true or false")
POFF = Dict{String,Float64}()                                   # restjoint: each control-power bound's first-order change by the return
ctrl_violated() = CTRLRESTORE && CTRL_ON && (any(c -> isfinite(c.now[]) && c.now[] > c.lmax, CTRL) ||
    (CTRL_PDR > 0 && any(c -> isfinite(c.pnow[]) && c.pnow[] < c.pmin[], CTRL)))
ctrl_ppar(c; grad=false) = string("cpdr ", CTRL_PDR, " ", CTRL_HINGE, " ", c.delta, " ", CTRL_PDRX, grad ? " grad" : "")
ctrl_basis(S) = basis_matrix(S.U, S.p, ncp(S), JXU[])
function ctrl_outline(S)
    CTRL_N == 0 && return spline_perturbed(S, 0.0)[1]
    Q = ctrl_basis(S) * rescale_P(S, copy(S.P))[1]; (Q[:, 1], Q[:, 2])
end
function ctrl_directions(S; h=1e-6)                                           # as opt_spline.jl spline_directions, on the JXfoil outline
    CTRL_N == 0 && return spline_directions(S; h=h)
    B = ctrl_basis(S); Q = B * rescale_P(S, copy(S.P))[1]; m = ncp(S) - 2; n = size(Q, 1); dX = zeros(n, m); dY = zeros(n, m)
    for (k, j) in enumerate(2:ncp(S)-1)
        Pp = copy(S.P); Pp[j, 1] += h * S.E[j, 1]; Pp[j, 2] += h * S.E[j, 2]
        Pm = copy(S.P); Pm[j, 1] -= h * S.E[j, 1]; Pm[j, 2] -= h * S.E[j, 2]
        Qp = B * rescale_P(S, Pp)[1]; Qm = B * rescale_P(S, Pm)[1]
        dX[:, k] = (Qp[:, 1] .- Qm[:, 1]) ./ (2h); dY[:, k] = (Qp[:, 2] .- Qm[:, 2]) ./ (2h)
    end
    Q[:, 1], Q[:, 2], dX, dY
end
function ctrl_perturbed(S, h)                                                  # as opt_spline.jl spline_perturbed, on the JXfoil outline
    CTRL_N == 0 && return spline_perturbed(S, h)
    B = ctrl_basis(S); outs = [ctrl_outline(S)]
    for j in 2:ncp(S)-1
        P = copy(S.P); P[j, 1] += h * S.E[j, 1]; P[j, 2] += h * S.E[j, 2]; Q = B * rescale_P(S, P)[1]; push!(outs, (Q[:, 1], Q[:, 2]))
    end
    outs
end
DAMPING = get(kv, "damping", "off") == "on"                 # the chord iteration halves an update that raises the residual
# resaccept: the largest of the six residuals (over cold) with which a trial is accepted (1e-6). With SST the k row of some trials
# stagnates near 1e-5 of cold in the chord iteration while the flow rows are at 1e-9 (a switch of the model flipping); 3e-5
# lets those trials through (opt_h_sst).
RESACC = num("resaccept", 1e-6)
# stagflow: the flow residual (over cold) below which a chord iteration that has stopped falling is taken as converged (1e-8).
# The SST runs stall at up to 5e-8 (opt_h_sst, iteration 73); 2e-7 lets them through.
STAGFLOW = num("stagflow", 1e-8)
# trimtol, cltol, trimsteps (28 Nov 2026, stage 22 on the full 197k level; defaults unchanged): on that mesh the direct Newton of
# the slow trim stalled near 1e-6 of cold (6.5e-7 and 2.7e-6 after 13 steps, k8r_m0150), so the trim's loop, which asks the lift
# to 1e-8, kept repeating cycles of fourteen Newton steps of about two minutes each. trimtol: the lift tolerance of that loop
# (1e-8); cltol: the lift tolerance of the chord iteration (1e-9; the trial's own lift check takes the larger of 1e-7 and cltol);
# trimsteps: the Newton steps of each flow convergence of the trim (14). With any of them set, each convergence returns the best
# iterate it visited (direct_newton!(...; best=true): the smallest largest-of-six residual), and prints its
# residual history (largest of the six over cold, step by step).
TRIMTOL = num("trimtol", 1e-8); CLTOL = num("cltol", 1e-9); TRIMSTEPS = Int(num("trimsteps", 14))
# trimpath=chord (28 Nov 2026, opt-in; default newton): the slow trim's incidence correction by the bordered chord iteration (flow
# and incidence together on the converged state's factorisation, the trials' path) instead of Newton from the old state at the new
# incidence, which on the 197k level cycles (k8r_m0150: a 0.07 deg correction ended at 6.5e-7, 2.7e-6, 1.4e-5 after 13 steps while
# the job's own state converged in two steps, 4.7e-7 -> 1.4e-12); the Newton steps follow if the chord iteration does not converge.
TRIMCHORD = get(kv, "trimpath", "newton") == "chord"
TRIMSTEP = num("trimstep", 0.2)                               # trimpath=chord: the largest incidence change (deg) of one chord-trim stage
# trimhalve, trimfallback (29 Nov 2026, opt-in; defaults 0 and newton: unchanged). At Mach 0.66 on the 197k level (k8r_m0660, the
# supercritical ramp point) the first chord stage over 0.084 deg diverged (4e-8 -> 2e-4 of cold in one pass: the shock moves several
# cells), and the Newton steps that followed diverged at every cycle (1.6e-6 -> 2e-5) while the incidence walked down 0.07 deg a cycle
# with the lift unchanged (13 cycles, 3.3 h). trimhalve=n: a stage that does not converge is tried again at half its size, at most n
# times, on the same factorisation (a retry costs chord passes only), and the next stage starts from twice the size that converged
# (never above trimstep). trimfallback=stop: when a stage gives up, the trim stops with an error instead of the Newton steps.
TRIMHALVE = Int(num("trimhalve", 0)); TRIMSTOP = get(kv, "trimfallback", "newton") == "stop"
get(kv, "trimfallback", "newton") in ("newton", "stop") || error("trimfallback must be newton or stop")
# clramp, clstart (29 Nov 2026, opt-in; default off: the target is cl throughout, unchanged). Stage 22 at Mach 0.734: the shape held
# from Mach 0.15 cannot carry the design lift (C_L 0.694 at the ramp's incidence, separated from its shock at x/c 0.47 to the trailing
# edge), so no start trim to cl = 0.824 exists. clstart=c0: the lift target of the start; clramp=d: before each iteration the target is
# raised by d (never above cl) and the current design trimmed to it by the chord stages (no Newton convergence first); a trim that
# fails leaves the target where it was for that iteration. The quasi-Newton pair across a raise is skipped (the memory is kept), and
# the stopping rule waits for the final target.
CLFINAL = CLT; CLRAMP = num("clramp", 0.0); CLRAMP > 0 && (CLT = num("clstart", CLT))
(CLRAMP > 0 && !(CLT <= CLFINAL)) && error("clstart must not exceed cl")
# clgate, clgateref (29 Nov 2026, opt-in; default off: every iteration raises, unchanged). k8_m0734_l2 (49k, Mach 0.734): a raise of
# 0.01 at every iteration outran the design (accepted steps 4e-4 down to 2e-5 chord, the chord iteration's reach); the lift-curve
# slope fell from 0.152 to 0.039 per deg as the shock-induced separation grew, and the trims stopped at C_L 0.7505, the design's
# maximum lift. clgate=f: the target is raised only when the last gradient's total dC_L/dalpha is at least f times the reference
# (clgateref, else the first gradient's of this run); otherwise the design is optimised at the lift it has. With the gate shut the
# stopping rule may end the run below the final target (a note says so).
# clgatestart (30 Nov 2026, opt-in; default none: unchanged): the slope the gate reads before this run's first gradient. Without it
# the gate is open at a start, so a run that continues another on a fresh mesh (k12_m0734c from k12_m0734b's last design, whose
# slope 0.0646 per deg was below the gate's 0.0813) would raise its target at once; with clgatestart=<the last slope> it waits.
CLGATE = num("clgate", 0.0); CLGATEREF = num("clgateref", NaN); DLA_LAST = num("clgatestart", NaN)
CLGATE > 0 && CLRAMP <= 0 && error("clgate needs clramp")
(haskey(kv, "clgatestart") && CLGATE <= 0) && error("clgatestart needs clgate")
gate_open() = CLGATE <= 0 || !isfinite(DLA_LAST) || DLA_LAST >= CLGATE * CLGATEREF
# cmrestore, cmrestfrac (30 Nov 2026, opt-in; default false: unchanged). k12_m0734 (49k, Mach 0.734) started 0.018 below its C_m
# bound (-0.110 against -0.092). A trial carries the descent step plus its share min(1, a / offmax) of the first-order return to
# the bound, and the line search accepted it only on a decrease of drag; where the return costs more drag than the descent step
# gains, no step size is accepted (the run stopped at iteration 9, "no acceptable step down to the smallest size", C_m -0.1005).
# cmrestore=true: while C_m is below its bound, a trial is also accepted when it raises C_m by at least cmrestfrac (0.5) of its
# share of the return, whatever its drag. Such a step keeps the trust radius (twice it when C_m rose by at least 0.9 of the share),
# and the stopping rule ignores the last three steps while one of them is such a step. At the bound the drag rule alone applies.
CMRESTORE = get(kv, "cmrestore", "false") == "true"; CMRESTFRAC = num("cmrestfrac", 0.5)
get(kv, "cmrestore", "false") in ("true", "false") || error("cmrestore must be true or false")
(CMRESTORE && !haskey(kv, "cmmin")) && error("cmrestore needs cmmin")
# kink, kinkx (30 Nov 2026, opt-in; default 0: unchanged). The step moves every node along its own normal by a smooth amplitude;
# round the nose the normals turn fast, so a smooth inward amplitude sharpens the tightest spot (the curvature grows as the step
# times its square) until the contour kinks: k12_m015 made a 14-degree concave kink behind the nose on the lower surface (x/c
# 0.007) and k12_m0734b turned it into a notch (82 degrees at one node, x/c 0.008), which squeezed the mesh column beside it and
# which the mesh generator refuses. kink=<deg>: after the normal move of every trial, each node within kinkx (0.10) chord of the
# leading edge whose contour turns the concave way by more than <deg> is moved halfway to the midpoint of its two neighbours,
# repeated until none does (unkink!); then the chord is rescaled and the bounds restored as before.
KINK = num("kink", 0.0); KINKX = num("kinkx", 0.10); UNKINK_LAST = (moves=0, dmax=0.0)
KINK < 0 && error("kink must be at least 0 (degrees)")
# param=spline (30 Nov 2026, opt-in; default param=nodes: unchanged). The user, after the twelfth form's nose was found to be a corner:
# "Let the nose radius of curvature be a user's input and use naca's 0006 for this case. Building option 1 with nurbs and step
# export." The outline is a clamped B-spline curve of degree 5 whose control points the optimiser moves; its keys (rmin, splinefrom,
# sp_hnose, sp_wnose, sp_ratio, sp_hmax, spline_degree, fdcheck, fdh) are explained in opt_spline.jl.
PARAM_SPLINE = get(kv, "param", "nodes") == "spline"
# (2 Dec 2026, development notes section 117; the user: "Let's do multipoint, with a weight of 80% at Mach 0.78 and 20% at Mach 0.83")
# mp2=<mach>:<weight> (param=spline): the objective is (1 - w) C_D at the job's Mach number (or key mach) plus w C_D at the second
# Mach number, both at the target lift on the same mesh. The second point starts from the first's state by Mach continuation and is
# trimmed; each iteration adds its fixed-lift adjoint gradient with weight w; each trial re-solves it (the bordered chord iteration
# with its own factorisation, the direct Newton as fallback), and acceptance, step size and the stopping rule use the objective.
# Bounds on the flow (C_m) stay at the first point.
# mp=<mach>:<cl>:<weight>[,<mach>:<cl>:<weight>...] (10 Dec 2026, development notes section 148; opt-in, param=nodes or spline): the
# general form. The objective is (1 - the sum of the weights) C_D at the design point (the job's Mach number or key mach, the lift
# cl) plus each weight times C_D at its own Mach number AND lift, all on the same mesh. Each point starts from the design point's
# state by Mach continuation at fixed incidence and is then trimmed to its lift; each iteration adds its fixed-lift adjoint
# gradient with its weight (on the nodes, or on the control points with param=spline); each trial re-solves every point (the
# bordered chord iteration with that point's factorisation, the direct Newton as fallback, both to that point's lift). Bounds on
# the flow (C_m, buffet, ...) stay at the design point. mp2=<mach>:<w> is the point (mach, design lift, w) of this list: same
# arithmetic as before, and still param=spline only. A lift of 0 or below in mp means the design lift (it follows clramp).
MPTS = NamedTuple{(:mach, :cl, :w),Tuple{Float64,Float64,Float64}}[]
if haskey(kv, "mp2")
    haskey(kv, "mp") && error("mp2 and mp cannot be used together")
    push!(MPTS, (mach=parse(Float64, split(kv["mp2"], ':')[1]), cl=NaN, w=parse(Float64, split(kv["mp2"], ':')[2])))
    PARAM_SPLINE || error("mp2 needs param=spline (key mp is the form for param=nodes)")
elseif haskey(kv, "mp")
    for s_ in split(kv["mp"], ',')
        f_ = parse.(Float64, split(s_, ':')); length(f_) == 3 || error("mp: each point is <mach>:<cl>:<weight>, got ", s_)
        push!(MPTS, (mach=f_[1], cl=f_[2] > 0 ? f_[2] : NaN, w=f_[3]))
    end
end
MP_ON = !isempty(MPTS); MP_WSUM = sum((p.w for p in MPTS); init=0.0)
MP_ON && (all(p -> 0 < p.w < 1, MPTS) && MP_WSUM < 1 || error("mp: each weight in (0, 1) and their sum below 1"))
ptcl(p) = isnan(p.cl) ? CLT : p.cl                                                   # a point's lift target
ptname(k) = @sprintf("point %d (Mach %.4f, C_L %.4f)", k + 1, MPTS[k].mach, ptcl(MPTS[k]))
MP = Ref{Any}(nothing); MPQ = Ref{Any}(nothing); JQ = Ref(NaN); JC = Ref(NaN); J_START = Ref(NaN)
"The objective: the design point's C_D c1 and the other points' C_D in cs (in the order of MPTS)."
mpobj(c1, cs) = (s_ = (1 - MP_WSUM) * c1; for k in eachindex(cs); s_ += MPTS[k].w * cs[k]; end; s_)
get(kv, "param", "nodes") in ("nodes", "spline") || error("param must be nodes or spline")
(!PARAM_SPLINE && any(k -> haskey(kv, k), ("rmin", "noseref", "splinefrom", "fdcheck", "cutnose", "cutx"))) && error("rmin, noseref, splinefrom, fdcheck, cutnose and cutx need param=spline")
TRIMTRACE = haskey(kv, "trimtol") || haskey(kv, "cltol") || haskey(kv, "trimsteps") || TRIMCHORD
REFRESH = num("refresh", 1.5e-4)                            # below this step size a failed chord iteration is repeated with a fresh Jacobian
METHOD = get(kv, "method", "sd"); METHOD in ("sd", "cg", "sqp") || error("method must be sd, cg or sqp")
(METHOD == "sqp" && MODE == "camber") && error("method=sqp is for mode=free")
STEPRULE = get(kv, "steprule", "double"); STEPRULE in ("double", "quad") || error("steprule must be double or quad")
OUT = joinpath(get(ENV, "TRANSONIC_DESIGNS", joinpath(@__DIR__, "runs")), tag); mkpath(OUT)
logio = open(joinpath(OUT, "log.txt"), "a")
say(args...) = (s = string(args...); println(s); println(logio, s); flush(stdout); flush(logio))
MP_ON || say("NOTE: one design point. The gain can be lost beside it: name neighbouring points with mp=<mach>:<lift>:<weight>,... and check the result at other Mach numbers and lifts.")

# ---- the job, its mesh settings and the generator -----------------------------------------------------------------------------
L0 = load_job(jobdir; level, vortex=true)
x_job = getq(L0)                                             # the job's state on this level (cold_reference below overwrites the solver's fields)
cond, set = L0.cond, L0.set
fine = deserialize(joinpath(jobdir, "mesh_nodes.jls"))
const NFOIL, NWAKE, NNORMAL = fine.NIF, fine.NIW, fine.NJ
const AMESH = Float64(cond["alpha_deg"])                     # the wake line of the mesh keeps the job's direction
"The working-level mesh nodes round the outline (px, py), ordered lower trailing edge -> nose -> upper trailing edge (the campaign's generator)."
function mesh_for(px, py)
    built = CMeshGen.marched_airfoil_mesh(CMeshGen.AirfoilPts(collect(px), collect(py)); n_foil=NFOIL, n_wake=NWAKE, n_normal=NNORMAL,
        dn1=Float64(cond["dn1"]), alpha_deg=AMESH, far=Float64(cond["far_chords"]), wake_aspect=Float64(set["wake_aspect"]))
    m = built.mesh; m.strip === nothing || error("the outline has a blunt trailing edge")
    M.newton_coarsen_nodes((X=m.X, Y=m.Y, NIW=m.NIW, NIF=m.NIF, NI=m.NI, NJ=m.NJ), level)
end
"The outline of a mesh: its surface nodes, both trailing-edge nodes included."
outline_of(nd) = ([nd.X[i, 1] for i in nd.NIW+1:nd.NIW+nd.NIF+1], [nd.Y[i, 1] for i in nd.NIW+1:nd.NIW+nd.NIF+1])
"The mesh that follows a displacement (vx, vy) of the interior surface nodes: each node's mesh line moves with it, faded over DECAY chords along the line."
function deform(nd, vx, vy)
    X = copy(nd.X); Y = copy(nd.Y); NJ = nd.NJ
    for (m, i) in enumerate(nd.NIW+2:nd.NIW+nd.NIF)
        (vx[m] == 0 && vy[m] == 0) && continue
        sd = 0.0
        for j in 1:NJ+1
            j > 1 && (sd += hypot(nd.X[i, j] - nd.X[i, j-1], nd.Y[i, j] - nd.Y[i, j-1]))
            t = min(sd / DECAY, 1.0); w = 1 - 3t^2 + 2t^3
            X[i, j] += vx[m] * w; Y[i, j] += vy[m] * w
        end
    end
    (X=X, Y=Y, NIW=nd.NIW, NIF=nd.NIF, NI=nd.NI, NJ=nd.NJ)
end
"""The cells of a mesh whose signed area (quad diagonals' cross product) has not the sign of the first cell's: their number, and
the smallest |area| of the mesh with its centre. (30 Nov 2026: the trial gate. k12_m015, remesh=false from the NACA 0018 to a 12 %
section: the morph squeezed the start mesh's nose cells to 0.24 % of their area by iteration 74, and iteration 75's first trial
folded 3 of them; the solver's metrics stopped the run.)"""
function folded_cells(nd)
    X, Y = nd.X, nd.Y; ni, nj = size(X)
    ar(i, j) = 0.5 * ((X[i+1, j+1] - X[i, j]) * (Y[i, j+1] - Y[i+1, j]) - (Y[i+1, j+1] - Y[i, j]) * (X[i, j+1] - X[i+1, j]))
    s = sign(ar(1, 1)); nf = 0; amin = Inf; at = (NaN, NaN)
    for j in 1:nj-1, i in 1:ni-1
        A = s * ar(i, j); A <= 0 && (nf += 1)
        A < amin && (amin = A; at = ((X[i, j] + X[i+1, j+1]) / 2, (Y[i, j] + Y[i+1, j+1]) / 2))
    end
    (n=nf, amin=amin, at=at)
end
"The turn of an outline at its interior nodes, in degrees, positive where it turns the concave way (the end nodes 0)."
function concave_turns(qx, qy)
    n = length(qx); t = zeros(n)
    for k in 2:n-1
        ax = qx[k] - qx[k-1]; ay = qy[k] - qy[k-1]; bx = qx[k+1] - qx[k]; by = qy[k+1] - qy[k]; t[k] = atand(ax * by - ay * bx, ax * bx + ay * by)
    end
    -sign(sum(t)) .* t
end
"""(key kink) Smooth the concave kinks of an outline near its leading edge in place: while a node within KINKX chord of the leading
edge turns the concave way by more than KINK degrees, it is moved halfway to the midpoint of its two neighbours. The end nodes never
move. Returns the number of node moves and the largest move (also kept in UNKINK_LAST, for the trial's line)."""
function unkink!(qx, qy)
    global UNKINK_LAST
    moves = 0; dmax = 0.0; n = length(qx); x0 = minimum(qx)
    for pass in 1:400
        c = concave_turns(qx, qy); bad = [k for k in 2:n-1 if qx[k] - x0 < KINKX && c[k] > KINK]
        isempty(bad) && break
        for k in bad
            dx = 0.5 * (0.5 * (qx[k-1] + qx[k+1]) - qx[k]); dy = 0.5 * (0.5 * (qy[k-1] + qy[k+1]) - qy[k])
            qx[k] += dx; qy[k] += dy; moves += 1; dmax = max(dmax, hypot(dx, dy))
        end
    end
    UNKINK_LAST = (moves=moves, dmax=dmax)
    moves, dmax
end

# ---- geometry of an outline -----------------------------------------------------------------------------------------------------
"x of the leading edge: the vertex of the parabola x(s) through the three points round the smallest x."
function leading_edge_x(px, py)
    k = argmin(px); (k == 1 || k == length(px)) && return px[k]
    s = arc(px, py); s1, s3 = s[k-1] - s[k], s[k+1] - s[k]; x1, x2, x3 = px[k-1], px[k], px[k+1]
    A = ((x1 - x2) / s1 - (x3 - x2) / s3) / (s1 - s3); B = (x1 - x2) / s1 - A * s1          # x(s) = A s^2 + B s + x2 through the three points
    A > 0 ? x2 - B^2 / (4A) : x2
end
"Linear interpolation of y at abscissa x on a polyline with monotone xs; also the segment and the weight of its first node."
function interp_at(xs, ys, x)
    inc = xs[end] > xs[1]
    k = inc ? clamp(searchsortedlast(xs, x), 1, length(xs) - 1) : clamp(length(xs) - searchsortedlast(reverse(xs), x), 1, length(xs) - 1)
    w = (xs[k+1] - x) / (xs[k+1] - xs[k]); (w * ys[k] + (1 - w) * ys[k+1], k, w)
end
"Maximum thickness (upper minus lower y at the same x) of an outline, its chordwise position, and the interpolation data there."
function max_thickness(px, py)
    k = argmin(px); xl, yl = px[1:k], py[1:k]; xu, yu = px[k:end], py[k:end]          # lower runs towards the nose, upper away from it
    x0, x1 = px[k], min(px[1], px[end]); best = (-Inf, 0.0)
    f(x) = interp_at(xu, yu, x)[1] - interp_at(xl, yl, x)[1]
    for x in range(x0 + 0.02 * (x1 - x0), x0 + 0.98 * (x1 - x0); length=1921); t = f(x); t > best[1] && (best = (t, x)); end
    h = 0.96 * (x1 - x0) / 1920; a, b = best[2] - h, best[2] + h; gr = (sqrt(5) - 1) / 2   # golden section round the best sample
    for _ in 1:60; c = b - gr * (b - a); d = a + gr * (b - a); f(c) > f(d) ? (b = d) : (a = c); end
    xs = (a + b) / 2; _, ku, wu = interp_at(xu, yu, xs); _, kl, wl = interp_at(xl, yl, xs)
    (t=f(xs), x=xs, upper=(k - 1 + ku, wu), lower=(kl, wl))                              # node indices in the whole outline
end
"Thickness (upper minus lower y) of an outline at the chordwise station x0 (as a fraction of the way from the leading to the trailing edge), with the interpolation data."
function thickness_at(px, py, x0)
    k = argmin(px); xl, yl = px[1:k], py[1:k]; xu, yu = px[k:end], py[k:end]
    xs = px[k] + x0 * (min(px[1], px[end]) - px[k])
    tu, ku, wu = interp_at(xu, yu, xs); tl, kl, wl = interp_at(xl, yl, xs)
    (t=tu - tl, x=xs, upper=(k - 1 + ku, wu), lower=(kl, wl))
end
"Smallest thickness of an outline between the chordwise stations a and b (fractions of chord), and where."
function min_thickness(px, py; a=0.02, b=0.99)
    k = argmin(px); x0, x1 = px[k], min(px[1], px[end]); best = (Inf, 0.0)
    for f in range(a, b; length=971)
        x = x0 + f * (x1 - x0); t = interp_at(px[k:end], py[k:end], x)[1] - interp_at(px[1:k], py[1:k], x)[1]; t < best[1] && (best = (t, f))
    end
    best
end
"Scale the outline about its trailing edge so that the leading edge is one chord ahead of it."
function rescale_chord(px, py)
    xt, yt = (px[1] + px[end]) / 2, (py[1] + py[end]) / 2; s = 1 / (xt - leading_edge_x(px, py))
    xt .+ s .* (px .- xt), yt .+ s .* (py .- yt), s
end
"Mean line of an outline at the chordwise stations xs: (upper + lower) / 2."
camber_line(px, py, xs) = (k = argmin(px); [(interp_at(px[k:end], py[k:end], x)[1] + interp_at(px[1:k], py[1:k], x)[1]) / 2 for x in xs])

# ---- flow at the target lift ---------------------------------------------------------------------------------------------------
REF = cold_reference(L0); setq!(L0, x_job)
"Set the incidence (degrees) of L; the unknowns become x."
set_alpha!(L, x, alpha) = (L.alpha = alpha; set_conditions!(L.s, L.cond, L.set, L.mach, alpha); setq!(L, x))
worst(L, x) = maximum(collect(residual_norms(L, residual(L, x))) ./ REF)                # all six residuals over the baseline's cold values
"Converge the flow on L from x by the direct Newton iteration; returns x."
function converge(L, x; tol=1e-10)
    tc = time()
    y, nh, _ = direct_newton!(L, copy(x); steps=TRIMSTEPS, tol=tol, ref=REF, r=2, tol6=1e-8, verbose=false, best=TRIMTRACE, ntclip=EN_ON)   # ntclip: trans=en only (4 Dec 2026)
    w = worst(L, y); w < 1e-7 || say(@sprintf("      (direct Newton ended at %.1e of cold after %d steps)", w, length(nh) - 1))
    TRIMTRACE && say("      (direct Newton, largest residual over cold by step: ", join([@sprintf("%.1e", maximum(h.six)) for h in nh], " "),
        @sprintf(" -> %.1e; C_L %.9f, alpha %.5f deg; %.0f s)", w, loads(L, y)[1], L.alpha, time() - tc))
    y
end
"dG/dalpha, dC_L/dalpha and dC_D/dalpha at fixed unknowns (central differences, per degree)."
function alpha_partials(L, x; da=0.02)
    a = L.alpha
    set_alpha!(L, x, a + da); Rp = residual(L, x); lp1 = loads(L, x)
    set_alpha!(L, x, a - da); Rm = residual(L, x); lm1 = loads(L, x)
    set_alpha!(L, x, a)
    (Rp .- Rm) ./ (2da), (lp1[1] - lm1[1]) / (2da), (lp1[2] - lm1[2]) / (2da)
end
"""The slow, robust path. Flow on the mesh `nd` at the target lift: direct Newton, then the incidence trimmed in steps of at
most 0.1 deg, each by Newton from the converged state at the old incidence (measured on this case, opt/debug_alpha_01.log:
0.1 deg takes four steps; a tangent-predicted start is worse, the model's upwind kink making the residual non-smooth along
it; 0.3 deg in one go does not converge). Returns (L, x, C_L, C_D).
target (10 Dec 2026, key mp): the lift to trim to; the default is the design target CLT, as before."""
function trimmed_flow(Lprev, nd, x0, alpha0; conv=true, target=CLT)
    L = lin_on_nodes(Lprev, nd); set_alpha!(L, x0, alpha0)
    x = conv ? converge(L, x0) : copy(x0)                                                # conv=false: x0 is already converged (clramp)
    chordok = TRIMCHORD; sfr = 1.0                                                       # sfr: the stage size as a fraction of trimstep (trimhalve)
    for cyc in 1:(TRIMCHORD ? (TRIMHALVE > 0 ? 40 : 24) : 12)
        cl, _ = loads(L, x)
        abs(cl - target) < TRIMTOL && break
        J, _ = jacobian(L, x; verbose=false); Fl = direct_lu(J)
        Ga, cla, _ = alpha_partials(L, x); gl, _ = load_gradient(L, x)
        dcl = cla + dot(gl, -(Fl \ Ga))                                                  # the total dC_L/dalpha (tangent solve)
        da = clamp((target - cl) / dcl, -0.1, 0.1)
        if chordok
            # trimpath=chord: flow and incidence together by the bordered chord iteration on this factorisation (the trials'
            # path), in STAGES: each stage's lift target is at most trimstep degrees of the tangent away (clt), its start the
            # tangent's incidence for it, and the factorisation is taken again at each stage's answer. Its divergence guard
            # measures against at least 1e-5 (wfloor; the trials' 100 times the start's residual refused k8r_m0350's first pass,
            # 9e-8 -> 1e-5), and a jump of 0.88 deg in one chord iteration diverges (t9_chordtest2: 2e-6 -> 3e-3 in one pass).
            # The Newton steps below take over for good if a stage does not converge.
            resq = nothing; nhv = 0
            while true
                dmax = sfr * TRIMSTEP * abs(dcl); clt = cl + clamp(target - cl, -dmax, dmax); dac = (clt - cl) / dcl
                trc = Float64[]; tq = time()
                resq = bordered_solve(L, L.nodes, x, L.alpha + dac, Fl, Ga, gl, cla; trace=trc, wfloor=1e-5, clt=clt)
                retry = resq === nothing && nhv < TRIMHALVE && abs(target - cl) > 1e-12
                say(@sprintf("      (chord trim stage %d from C_L %.9f at %.5f deg to C_L %.6f, started at %.5f deg: %s; flow residuals %s; %.0f s)", cyc, cl, L.alpha, clt, L.alpha + dac,
                    resq !== nothing ? @sprintf("%d passes to C_L %.9f at %.5f deg, residual %.1e", resq[5], resq[3], resq[1].alpha, worst(resq[1], resq[2])) :
                    retry ? "did not converge, tried again at half the size" : TRIMSTOP ? "did not converge, the trim stops" : "did not converge, Newton steps follow",
                    join([@sprintf("%.0e", w) for w in trc[unique(vcat(1:min(3, length(trc)), max(1, length(trc) - 2):length(trc)))]], " "), time() - tq))
                retry || break
                nhv += 1; sfr = min(sfr, abs(clt - cl) / (TRIMSTEP * abs(dcl))) / 2       # trimhalve: the same factorisation, half the change just tried
            end
            if resq !== nothing
                L, x = resq[1], resq[2]; TRIMHALVE > 0 && (sfr = min(1.0, 2sfr)); continue
            end
            chordok = false
            set_alpha!(L, x, L.alpha)                                                    # the solver's fields back on this state
            TRIMSTOP && error(@sprintf("trimfallback=stop: the chord trim gave up at C_L %.9f, alpha %.5f deg (target C_L %.6f)", cl, L.alpha, target))
        end
        xs = copy(x); set_alpha!(L, xs, L.alpha + da); x = converge(L, xs)
    end
    cl, cd = loads(L, x)
    (TRIMSTOP && abs(cl - target) >= TRIMTOL) && error(@sprintf("trimfallback=stop: the trim ended at C_L %.9f, alpha %.5f deg, outside trimtol of the target %.6f", cl, L.alpha, target))
    L, x, cl, cd
end
"""The fast path. Flow AND incidence on the mesh `nd` for C_L = target, from the state x0 at alpha0, by chord iterations of the
bordered system with the factorisation `Fl`, dG/dalpha `Ga`, dC_L/dq `gl` and dC_L/dalpha (explicit part) `cla` of the last
accepted design. Returns (L, x, C_L, C_D, iterations) or nothing if it does not converge."""
function bordered_chord(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; its=60, tol=1e-11, trace=nothing, wfloor=1e-9, clt=CLT)
    L = lin_on_nodes(Lprev, nd); x = copy(x0); set_alpha!(L, x, alpha0)
    z2 = Fl \ Ga; den = cla - dot(gl, z2); w0 = Inf
    # floors of the two turbulence unknowns: a thousandth of their smallest value in the starting state. (A fixed 1e-12, right for
    # the Spalart-Allmaras variable, is ABOVE the free-stream k of an SST job: it altered the far field and left the k residual
    # at 1e-5 of cold with the flow rows converged, opt_h_sst's first start.)
    ws = Float64[]
    # (3 Dec 2026: nv(L) unknowns per cell, 7 with the AFT transition model, whose n and g carry no sign condition: no floor on them)
    nvl = nv(L); floor5 = 1e-3 * minimum(view(x0, 5:nvl:nvl*ncell(L))); floor6 = nvl == 7 ? -Inf : 1e-3 * minimum(view(x0, 6:nvl:nvl*ncell(L)))
    try
        for it in 0:its
            R = residual(L, x); cl, cd = loads(L, x)
            # w: the four flow rows (the convergence measure since run A); w6: all six, the turbulence rows included. With SST the
            # turbulence rows converge later than the flow rows: stopping on w alone left them at 1e-5 of cold, the trial was then
            # refused by the six-residual check and the step shrank at every iteration (opt_h_sst, iterations 7 to 27)
            rn = collect(residual_norms(L, R)) ./ REF; w = maximum(rn[1:4]); w6 = maximum(v for v in rn if isfinite(v)); it == 0 && (w0 = w)
            (w < tol && w6 < 1e-7 && abs(cl - clt) < CLTOL) && return (L, x, cl, cd, it)
            # an iteration that has stagnated just above the tolerance at its last pass is converged for every purpose here
            # (opt_c_cg: 4e-11 of cold after 61 passes was refused by the 1e-11 tolerance)
            # (the SST runs stagnate at 1e-9, opt_h_sst iteration 27; a residual below 1e-8 that has not halved in eight passes is
            # taken as stagnated at once instead of after all the passes)
            push!(ws, w)
            ((it == its || (it >= 10 && w > 0.5 * ws[end-8])) && w < STAGFLOW && w6 < RESACC && abs(cl - clt) < CLTOL) && return (L, x, cl, cd, it)
            trace === nothing || push!(trace, w)
            (isfinite(w) && w < 100 * max(w0, wfloor)) || return nothing   # wfloor: the trim's guard (trimpath=chord) measures against at least 1e-5
            z1 = Fl \ R
            dal = -((cl - clt) - dot(gl, z1)) / den                                       # the incidence correction of the bordered system
            dal = clamp(dal, -0.05, 0.05)
            # the turbulence unknowns stay positive: an update left one near-wall cell at -8e-9 (run B, iteration 2), and the
            # finite-difference Jacobian of the next gradient was singular there; the converged values are 5e-10 and above
            positive!(y) = (@inbounds for k in 5:nvl:nvl*ncell(L); y[k] = max(y[k], floor5); y[k+1] = max(y[k+1], floor6); end; y)
            if DAMPING && it > 0
                # damping=on: the update is halved (down to 1/16) while it raises the flow residual by more than a fifth. A
                # full update that overshoots sent the iteration away from a design whose own state was converged to 1e-11
                # (opt_c_cg, iteration 61: residuals 2e-3, 7e-4, 1e-3, 2e-2, ... for a step of 2.6e-5 chord)
                a0_ = L.alpha; lam = 1.0; xt = x
                while true
                    xt = positive!(x .- lam .* (z1 .+ z2 .* dal)); set_alpha!(L, xt, a0_ + lam * dal)
                    wt = try maximum(collect(residual_norms(L, residual(L, xt)))[1:4] ./ REF[1:4]) catch; Inf end
                    ((isfinite(wt) && wt < 1.2 * w) || lam <= 1 / 16) && break
                    lam /= 2
                end
                x = xt
            else
                x .-= z1 .+ z2 .* dal; positive!(x)
                set_alpha!(L, x, L.alpha + dal)
            end
        end
    catch err                                                                             # the iteration left the physical states (the residual throws there)
        return nothing
    end
    nothing
end

# krylov=false|fallback|true (29 Nov 2026, opt-in; default false: the chord iteration only, unchanged). The chord iteration above
# is the stationary iteration (x, alpha) <- (x, alpha) - P^-1 F with P the bordered matrix of the last accepted design (its LU Fl):
# it diverges once a step moves a shock several cells (stage 3 at Mach 0.734 on 49k: steps limited to 1e-4 chord), and the Newton
# fallback costs an LU of the mesh per step. bordered_krylov: inexact Newton on F(x, alpha) = [R(x, alpha); C_L(x, alpha) - clt],
# each step solved by right-preconditioned GMRES with the SAME P (the chord iteration's block elimination for the incidence) and
# the CURRENT bordered Jacobian applied matrix-free (central differences of the residual and the lift along the direction, two
# residual evaluations per product), then a backtracking line search on the scaled residual. No new factorisation. krylov=fallback:
# the chord iteration first, this when it does not converge; krylov=true: this instead of the chord iteration. Keys: krym (largest
# GMRES dimension, 40), kryeta (its relative tolerance, 0.1), kryits (Newton steps, 25).
KRYLOV = get(kv, "krylov", "false"); KRYLOV in ("false", "fallback", "true") || error("krylov must be false, fallback or true")
KRY_M = Int(num("krym", 40)); KRY_ETA = num("kryeta", 0.1); KRY_ITS = Int(num("kryits", 25)); KRY_STATS = Ref((newton=0, products=0, seconds=0.0))
KRY_DEBUG = get(kv, "krydebug", "false") == "true"                    # one line per Newton-GMRES step
"""Right-preconditioned GMRES (modified Gram-Schmidt, no restart): approximately solve A(P(y)) = b in the 2-norm from y = 0.
`op(v)` = A(P(v)) for the scaled system. Returns (y, relative residual, iterations)."""
function gmres_mgs(op, b, m, eta)
    beta = norm(b); n = length(b); (beta == 0 || !isfinite(beta)) && return (zeros(n), 0.0, 0)
    V = zeros(n, m + 1); H = zeros(m + 1, m); V[:, 1] .= b ./ beta; cs = zeros(m); sn = zeros(m); g = zeros(m + 1); g[1] = beta; k = 0
    for j in 1:m
        w = op(view(V, :, j)); isfinite(norm(w)) || break
        for i in 1:j; H[i, j] = dot(view(V, :, i), w); w .-= H[i, j] .* view(V, :, i); end
        hn = norm(w); H[j+1, j] = hn; hn > 0 && (V[:, j+1] .= w ./ hn)          # (hn: tested below for a breakdown; the rotation zeroes H[j+1, j])
        for i in 1:j-1                                                                   # the earlier Givens rotations on the new column
            t = cs[i] * H[i, j] + sn[i] * H[i+1, j]; H[i+1, j] = -sn[i] * H[i, j] + cs[i] * H[i+1, j]; H[i, j] = t
        end
        d = hypot(H[j, j], H[j+1, j]); cs[j] = H[j, j] / d; sn[j] = H[j+1, j] / d; H[j, j] = d; H[j+1, j] = 0.0
        g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]; k = j
        (abs(g[j+1]) <= eta * beta || hn == 0) && break
    end
    k == 0 && return (zeros(n), 1.0, 0)
    yk = UpperTriangular(H[1:k, 1:k]) \ g[1:k]
    (V[:, 1:k] * yk, abs(g[k+1]) / beta, k)
end
"""The flow AND incidence on the mesh `nd` for C_L = clt from (x0, alpha0) by inexact Newton-GMRES preconditioned with the last
accepted design's bordered matrix (LU `Fl`, dG/dalpha `Ga`, dC_L/dq `gl`, dC_L/dalpha `cla`); the same returns and convergence
tests as bordered_chord. Returns (L, x, C_L, C_D, Newton steps) or nothing."""
function bordered_krylov(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; kw...)
    tk0 = time(); cnt = Ref(0); KRY_STATS[] = (newton=0, products=0, seconds=0.0)
    r = _bordered_krylov(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla, cnt; kw...)
    KRY_STATS[] = (newton=r === nothing ? -1 : r[5], products=cnt[], seconds=time() - tk0)
    r
end
function _bordered_krylov(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla, cnt; its=KRY_ITS, tol=1e-11, trace=nothing, wfloor=1e-9, clt=CLT)
    L = lin_on_nodes(Lprev, nd); x = copy(x0); alpha = alpha0; set_alpha!(L, x, alpha); N = length(x); nvl = nv(L); nc = nvl * ncell(L)
    z2 = Fl \ Ga; den = cla - dot(gl, z2); w0 = Inf; ws = Float64[]
    floor5 = 1e-3 * minimum(view(x0, 5:nvl:nc)); floor6 = nvl == 7 ? -Inf : 1e-3 * minimum(view(x0, 6:nvl:nc))
    positive!(y) = (@inbounds for k in 5:nvl:nc; y[k] = max(y[k], floor5); y[k+1] = max(y[k+1], floor6); end; y)
    # row scaling: each flow row by its cell volume and the family's physical scale and cold reference (residual_norms), the
    # turbulence rows by their cold reference, the vortex row by its own size, the lift row by 1
    s = L.s; u = max(hypot(Float64(s.uxi), Float64(s.uyi)), 1e-3); r_ = max(Float64(s.rho_inf), 1e-12); e_ = max(Float64(s.eint * s.T_inf), u * u)
    scf = (r_, r_ * u, r_ * u, r_ * e_); D = ones(N + 1)
    for p in 1:ncell(L), v in 1:nvl
        i = (p - 1) % s.NI + 1; j = (p - 1) ÷ s.NI + 1
        D[v+nvl*(p-1)] = v <= 4 ? 1 / (Float64(s.vol[i, j]) * scf[v] * REF[v]) : 1 / REF[v]
    end
    N > nc && (D[N] = 1 / max(abs(x[N]), 1e-3 * u))
    # the step of a product is measured against each VARIABLE TYPE's largest magnitude: measured per unknown (scale_vector, down to
    # 7e-9 for near-wall velocities) the step fell to 1e-15..1e-20 and the product was wrong by 5 % to 100 times on the 12k level,
    # against 1e-7..5e-5 of the exact J v per type (a trial)
    tmax = [max(maximum(abs, view(x, t:nvl:nc)), t >= 6 && nvl == 7 ? 1.0 : 0.0) for t in 1:nvl]   # (AFT n, g: at least 1)
    Sx = vcat([tmax[mod1(k, nvl)] for k in 1:nc], N > nc ? [max(abs(x[N]), 1e-3 * u)] : Float64[])
    precond(y) = (z1 = Fl \ Vector{Float64}(y[1:N]); dal = (y[N+1] - dot(gl, z1)) / den; vcat(z1 .- z2 .* dal, dal))
    function Ffun(xq, aq)
        set_alpha!(L, xq, aq); Rq = residual(L, xq); cq, dq = loads(L, xq)
        (vcat(Rq, cq - clt), cq, dq, Rq)
    end
    try
        for it in 0:its
            F, cl, cd, R = Ffun(x, alpha)
            rn = collect(residual_norms(L, R)) ./ REF; w = maximum(rn[1:4]); w6 = maximum(v for v in rn if isfinite(v)); it == 0 && (w0 = w)
            (w < tol && w6 < 1e-7 && abs(cl - clt) < CLTOL) && return (L, x, cl, cd, it)
            push!(ws, w)
            ((it == its || (it >= 4 && w > 0.5 * ws[end-3])) && w < STAGFLOW && w6 < RESACC && abs(cl - clt) < CLTOL) && return (L, x, cl, cd, it)
            trace === nothing || push!(trace, w)
            (isfinite(w) && w < 100 * max(w0, wfloor)) || return nothing
            it == its && return nothing
            merit = norm(D .* F)
            # the current bordered Jacobian along d = (dx, dalpha), central differences with each unknown moved at most 1e-7 of its scale
            function Jd(d)
                h = 1e-7 / max(maximum(abs.(view(d, 1:N)) ./ Sx), abs(d[N+1]), 1e-300)
                Fp, _, _, _ = Ffun(x .+ h .* view(d, 1:N), alpha + h * d[N+1]); Fm, _, _, _ = Ffun(x .- h .* view(d, 1:N), alpha - h * d[N+1])
                cnt[] += 1; (Fp .- Fm) ./ (2h)
            end
            # the scaled, right-preconditioned system D A P^-1 D^-1 y = -D F (close to the identity when P is close to A); dx = P^-1 D^-1 y
            y, rel, kk = gmres_mgs(v -> D .* Jd(precond(v ./ D)), -(D .* F), KRY_M, KRY_ETA)
            d = precond(y ./ D); d[N+1] = clamp(d[N+1], -0.1, 0.1)
            lam = 1.0; xt = x; at = alpha; ok = false; mt = Inf
            while lam >= 1 / 32
                xt = positive!(x .+ lam .* view(d, 1:N)); at = alpha + lam * d[N+1]
                Ft = try Ffun(xt, at)[1] catch; fill(Inf, N + 1) end
                mt = norm(D .* Ft); (isfinite(mt) && mt < (1 - 1e-4 * lam) * merit) && (ok = true; break)
                lam /= 2
            end
            KRY_DEBUG && say(@sprintf("            (Newton-GMRES step %d: flow residual %.1e of cold, C_L error %.1e; GMRES %d iterations to %.2e; line search %.4f: merit %.3e -> %.3e)",
                it, w, cl - clt, kk, rel, ok ? lam : 0.0, merit, mt))
            ok || (set_alpha!(L, x, alpha); return nothing)
            x = xt; alpha = at
        end
    catch err
        KRY_DEBUG && say("            (Newton-GMRES stopped by an error: ", sprint(showerror, err)[1:min(end, 200)], ")")
        return nothing
    end
    nothing
end
"The flow re-solve of a trial or a trim stage by the key krylov: the chord iteration, Newton-GMRES, or the first then the second."
function bordered_solve(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; kw...)
    KRYLOV == "true" && return bordered_krylov(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; kw...)
    r = bordered_chord(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; kw...)
    (r === nothing && KRYLOV == "fallback") || return r
    tq = time(); rk = bordered_krylov(Lprev, nd, x0, alpha0, Fl, Ga, gl, cla; kw...)
    say(@sprintf("         (the chord iteration did not converge; Newton-GMRES with the same factorisation: %s; %d products, %.0f s)",
        rk === nothing ? "did not converge either" : @sprintf("%d Newton steps", rk[5]), KRY_STATS[].products, time() - tq))
    rk
end

"""The flow on L brought from its Mach number to `mtarget` at fixed incidence and Reynolds number: steps of at most `dm`, each
started from the converged state rescaled by low-speed similarity (velocities, the turbulence unknowns and the far-field vortex
with the speed ratio r, the departures of density and temperature from the free stream with r^2) and converged by the direct
Newton iteration; a step that does not converge is halved. Returns the state."""
function mach_continuation!(L, x, mtarget; dm=num("dmach", 0.02))
    sa = get(L.set, "turbulence", "sst") == "sa"; nvl = nv(L); nc = nvl * ncell(L)
    freestream(m) = (set_conditions!(L.s, L.cond, L.set, m, L.alpha); getq(L)[1:nvl])        # set_conditions! fills the fields with the free stream
    while abs(L.mach - mtarget) > 1e-12
        m0 = L.mach; m1 = m0 + clamp(mtarget - m0, -dm, dm); r = m1 / m0
        q0 = freestream(m0); q1 = freestream(m1); sc = (r^2, r, r, r^2, sa ? r : r^2, r)
        y = copy(x)
        # (AFT, 3 Dec 2026: n and g keep their values: amplification and intermittency do not scale with the speed)
        for k in 0:nvl:nc-nvl, v in 1:nvl; y[k+v] = (nvl == 7 && v >= 6) ? x[k+v] : (v == 6 && sa) ? q1[v] : q1[v] + sc[v] * (x[k+v] - q0[v]); end
        L.vortex && (y[end] = r * x[end])
        L.mach = m1; setq!(L, y)
        z = try converge(L, y) catch err; say("      (Mach ", m1, ": ", sprint(showerror, err)[1:min(end, 120)], ")"); nothing end
        if z === nothing || worst(L, z) > 1e-7
            L.mach = m0; set_conditions!(L.s, L.cond, L.set, m0, L.alpha); setq!(L, x); dm /= 2
            dm < 1e-3 && error("the Mach continuation stalled at Mach ", m0, ": start from a job marched at Mach ", mtarget)
            continue
        end
        x = z; cl, cd = loads(L, x); say(@sprintf("   Mach %.4f: C_L %.6f, C_D %.7f at alpha %.4f deg, residual %.1e", m1, cl, cd, L.alpha, worst(L, x)))
    end
    x
end

# ---- gradient -------------------------------------------------------------------------------------------------------------------

# ---- the step -------------------------------------------------------------------------------------------------------------------
smooth(g, gr) = contour_lowpass(g, gr.x, gr.y, gr.ds; cutoff, order, atten, components=comps)[1]
"Gradients (per unit surface length, on the interior nodes) of the leading edge's x and of the maximum thickness with respect to a normal displacement."
function constraint_gradients(px, py, gr)
    n = length(gr.x); gc = zeros(n); k = argmin(gr.x); gc[k] = gr.nx[k] / gr.ds[k]         # the nose node moves in x by d n_x
    th = max_thickness(px, py); gt = zeros(n)
    for (kk, w) in (th.upper, th.lower), (node, wt) in ((kk, w), (kk + 1, 1 - w))
        m = node - 1                                                                        # outline index -> interior-node index
        (1 <= m <= n) || continue
        gt[m] += wt / (abs(gr.ny[m]) * gr.ds[m])                                            # y at a fixed x changes by d / |n_y| outwards on both surfaces
    end
    gc, gt, th
end
"Gradient (per unit surface length, on the interior nodes) of a thickness given by its interpolation data `th` (max_thickness or thickness_at) with respect to a normal displacement."
function thickness_gradient(th, gr)
    n = length(gr.x); gt = zeros(n)
    for (kk, w) in (th.upper, th.lower), (node, wt) in ((kk, w), (kk + 1, 1 - w))
        m = node - 1; (1 <= m <= n) || continue
        gt[m] += wt / (abs(gr.ny[m]) * gr.ds[m])
    end
    gt
end
"""The thickness over the range XA to XB sampled at 361 stations: the stations (fractions of chord) and the thicknesses. With
XA = 0 (30 Nov 2026) the station x = 0 is dropped: there the thickness and the envelope are both zero for every shape, so the bound
holds identically, has no gradient, and would only enter the active set as an empty row; the first station is then XB / 360
(0.0025 for xto = 0.90)."""
function range_thickness(px, py)
    k = argmin(px); x0, x1 = px[k], min(px[1], px[end]); fs = collect(range(XA, XB; length=361)); XA == 0 && popfirst!(fs)
    fs, [interp_at(px[k:end], py[k:end], x0 + f * (x1 - x0))[1] - interp_at(px[1:k], py[1:k], x0 + f * (x1 - x0))[1] for f in fs]
end
"Smallest thickness over the range XA to XB and its station."
range_min(px, py) = ((fs, ts) = range_thickness(px, py); k = argmin(ts); (ts[k], fs[k]))
"Thickness of the symmetric NACA 4-digit section of thickness t at the chordwise station x (closed trailing edge)."
naca_thickness(t, x) = 10t * (0.2969 * sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
"Lower bound of the thickness at the chordwise station f of the range: the envelope (key envelope), or the constant TLOC."
floor_at(f) = ENVT > 0 ? (NOSET > 0 ? nose_floor(f) : ENVF * ref_thickness(f)) : TLOC
"Thickness of the envelope's section at the station f: the NACA section of thickness ENVT, or (key refairfoil, a file) the reference's."
ref_thickness(f) = isempty(REF_TX) ? naca_thickness(ENVT, f) : lin_at(REF_TX, REF_TT, f)
"(key noseenv) The envelope blended at the nose into the NACA section of thickness NOSET over the length NOSEX (see the key)."
nose_floor(f) = (b = ENVF * naca_thickness(ENVT, f); b + (naca_thickness(NOSET, f) - b) * exp(-(f / NOSEX)^2))
"""The quantity the range bound holds, at the range's stations: the thickness (bound TLOC); with the envelope, the margin of the
thickness over it (bound 0). RANGE_B is the bound."""
range_values(px, py) = ENVT > 0 ? ((fs, ts) = range_thickness(px, py); (fs, ts .- floor_at.(fs))) : range_thickness(px, py)
"Smallest margin of the thickness over the envelope in the range, and its station."
envelope_min(px, py) = ((fs, ms) = range_values(px, py); k = argmin(ms); (ms[k], fs[k]))
"""Stations of the range XA to XB at which the local-thickness bound is reached: the local minima of the thickness (with the
envelope: of the margin over it; the ends of the range included) that are within `tol` of the bound, the lowest first, no two
closer than `sep` chords (the smooth thickness fields of closer stations are nearly the same field)."""
function low_stations(px, py, tol; sep=0.12)
    fs, ts = range_values(px, py); n = length(fs); cand = Int[]
    for k in 1:n
        (k == 1 || ts[k] <= ts[k-1]) && (k == n || ts[k] < ts[k+1]) && ts[k] <= RANGE_B + tol && push!(cand, k)
    end
    st = Float64[]
    for k in sort(cand; by=k -> ts[k]); all(abs(fs[k] - fq) >= sep for fq in st) && push!(st, fs[k]); end
    st
end
"""(Earlier form, kept for reference.) The outline moved along its normals by the node displacements d (interior nodes), then
rescaled to unit chord and corrected along the smooth thickness field dT until the maximum thickness is `ttarget` again."""
function retract(px, py, d, gr, gt, dT, ttarget)
    qx = copy(px); qy = copy(py)
    qx[2:end-1] .+= d .* gr.nx; qy[2:end-1] .+= d .* gr.ny
    scale = 1.0; its = 0; slope = sum(gr.ds .* gt .* dT)                                    # thickness gained per unit of the field dT
    for k in 1:10
        qx, qy, s = rescale_chord(qx, qy); scale *= s
        t = max_thickness(qx, qy).t; its = k
        (abs(t - ttarget) < 1e-10 && abs(s - 1) < 1e-10) && break
        c = (ttarget - t) / slope
        qx[2:end-1] .+= c .* dT .* gr.nx; qy[2:end-1] .+= c .* dT .* gr.ny
    end
    qx, qy, scale, max_thickness(qx, qy).t, its
end

# ---- camber-only design (mode=camber): the thickness distribution is kept ---------------------------------------------------------
# The max-thickness constraint alone lets the optimiser thin the rear of the section to nothing (opt_a: zero thickness over the
# last per cent of chord after 20 iterations, ledger section 112). Here every point of both surfaces at the chordwise station x
# moves vertically by the same c(x): the thickness distribution, the maximum thickness and the chord's extent in x are kept
# exactly, and what is designed is the mean line. c is given on a uniform chordwise grid; the step is the steepest descent in the
# chordwise low-pass metric of design_smooth.jl (order `order`, period `cutoff` chords reduced to `atten`), c free at the leading
# edge (the nose can droop) and zero at the trailing edge.
const CGRID = collect(range(0.0, 1.0; length=241))
"c at the abscissae xs (linear interpolation on CGRID, clamped to [0, 1])."
function camber_at(c, xs)
    h = CGRID[2] - CGRID[1]
    [(t = clamp(x, 0.0, 1.0) / h; k = min(floor(Int, t) + 1, length(CGRID) - 1); f = t - (k - 1); (1 - f) * c[k] + f * c[k+1]) for x in xs]
end
"The descent direction c on CGRID (largest value one) for the node gradient g, and the predicted change of C per unit of it."
function camber_direction(g, gr)
    K = length(CGRID); h = CGRID[2] - CGRID[1]; gk = zeros(K)
    for m in eachindex(gr.x)                                                               # dC = sum over nodes of g n_y c(x_m) ds: the transpose of the interpolation
        t = clamp(gr.x[m], 0.0, 1.0) / h; k = min(floor(Int, t) + 1, K - 1); f = t - (k - 1); v = g[m] * gr.ny[m] * gr.ds[m]
        gk[k] += (1 - f) * v; gk[k+1] += f * v
    end
    # camber_le=fixed (default): c is zero at the leading edge as well, so the chord line stays where it is and c is the change of
    # the camber relative to it. With the leading edge free (camber_le=free, the first form) most of each step was a near-rigid
    # rotation of the section about its trailing edge, which the incidence trim undoes (opt_b_free_nose: the largest displacement
    # at the leading edge in every iteration); a rotation is not a design change, and any mean line can be turned onto this chord.
    ell = lowpass_length(; cutoff, order, atten); free = get(kv, "camber_le", "fixed") == "free" ? (1:K-1) : (2:K-1)
    c = zeros(K)
    setprecision(BigFloat, 256) do
        A = lowpass_block(BigFloat.(CGRID), fill(BigFloat(h), K); ell, order)[free, free]
        c[free] .= Float64.(band_solve(A, BigFloat.(gk[free]), order))
    end
    c .= .-c ./ maximum(abs, c)
    c, dot(gk, c)
end

include(joinpath(@__DIR__, "opt_constraints.jl"))    # the bounds, the gradient with the moment, the JXfoil interface, the direction
include(joinpath(@__DIR__, "opt_transition.jl"))       # trans=en (4 Dec 2026): free transition, the e^N point of the RANS pressure
include(joinpath(@__DIR__, "opt_sqp.jl"))            # method=sqp: the quasi-Newton operator and the trust radius
PARAM_SPLINE && include(joinpath(@__DIR__, "opt_spline.jl"))  # param=spline: the design curve, its metric, direction, restoration and checks
(BUFFET_ON && MODE == "camber") && error("the buffet bound is for mode=free")
BUFFET_ON && include(joinpath(@__DIR__, "opt_buffet.jl"))    # the buffet bound (finite differences of re-converged eigenvalues)
# enfdcheck (11 Dec 2026, W1.11, development notes section 155; opt-in, nothing changes without the key): the free-transition gradient against
# re-converged fixed points of flow and trips (en_fdcheck, below the start)
ENFD_ON = haskey(kv, "enfdcheck")
ENFD_ON && !(PARAM_SPLINE && EN_ON) && error("enfdcheck needs param=spline and trans=en")
ENFD_ON && haskey(kv, "fdcheck") && error("enfdcheck and fdcheck are two checks: give one of them")
ENFD_TOL = num("enfdtol", 1e-11); ENFD_TTOL = num("enfdttol", 1e-10); ENFD_ITS = Int(num("enfdits", 80))
# (11 Dec 2026, W1.11b, development notes section 156; opt-in) enfdguard: the divergence guard's factor (default 1e3); enfdcont=1: each coupled
# flow of a larger step starts from the converged flow of the next smaller step of the same variable and sign (from the base if it failed)
ENFD_GUARD = num("enfdguard", 1e3); ENFD_CONT = get(kv, "enfdcont", "0") in ("1", "true")
get(kv, "enfdcont", "0") in ("0", "1", "true", "false") || error("enfdcont must be 0, 1, true or false")   # (review W1.11b F1)
(isfinite(ENFD_GUARD) && ENFD_GUARD > 1) || error("enfdguard must be a finite factor above 1")              # (review W1.11b F1)
# (12 Dec 2026, W1.11e, development notes section 158; opt-in, nothing changes without the key) enfdsolve: how a coupled flow is solved.
# chord (default): the chord iteration above, unchanged. nested: the reduced problem G(t) = T(q(t)) - t = 0 in the two trips, q(t) the
# flow converged with the trips frozen at t (the frozen chord iteration), T its e^N reading; safeguarded quasi-Newton steps
# t += K^-1 G (K = I + V'J^-1 U at the base, Broyden-updated between points of the same rules), the upper trip kept in a bracket of
# the sign of G_u on one reading rule at a time, from the start's (regula falsi with the Illinois halving, bisection at a hand-over or
# when the bracket does not shrink): the first fixed point met from the start; see enfd_nested.
# fallback: the chord iteration first, the nested solve from the same start when it fails. enfdnits: the nested solve's outer
# iterations (120).
# (12 Dec 2026, the independent review of the W1.11e remedy, development notes 158.7; still opt-in) under nested and fallback: a flow's search targets the
# base's upper reading rule; a branch is closed only when its hand-over bracket is bisected below 1e-10 chord (no slope bound) and both
# its ends have the lower trip settled (else re-evaluated); NO FIXED POINT only when the rule the search returns to is closed too, worded for its
# interval; a flow of the nested solve keeps its verdict, iterations, |G| and LU count in its record and log line; a fixed point with a
# surface on the separation rule is marked and never used for a gradient (the base refuses it). The keys warn without enfdcheck.
# enfdnits now 80 (a closure to 1e-10 from a 2e-3 step takes about 25 bisections).
# (12 Dec 2026, the re-review of v2, development notes 158.11; still opt-in) NO FIXED POINT is stated on one closed bracket where the reading
# jumps through G_u = 0, at 1e-10 chord resolution, never on a span covering two; enfdnits now 120 (four reading labels, so up to three
# closures in one search).
ENFD_SOLVE = get(kv, "enfdsolve", "chord"); ENFD_SOLVE in ("chord", "nested", "fallback") || error("enfdsolve must be chord, nested or fallback")
ENFD_NITS = Int(num("enfdnits", 120)); ENFD_NITS >= 2 || error("enfdnits must be at least 2")
ENFD_KEYWARN = !ENFD_ON && any(k -> haskey(kv, k), ("enfdsolve", "enfdnits")); ENFD_KEYWARN && say("warning: enfdsolve and enfdnits act only with enfdcheck; ignored")

# ---- start ----------------------------------------------------------------------------------------------------------------------
say("=== ", tag, ": drag minimisation at C_L = ", CLT, "; job ", ARGS[1], ", level 1/", level, "; flux ", get(ENV, "LUDWIG_KINETIC_FLUX", "default"),
    " floor ", get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"), ", turbulence ", get(set, "turbulence", "sst"), ", model advection ", get(ENV, "LUDWIG_TURB_ADVECTION", "upwind"),
    "; step fields ", join(comps, ","), ", cut-off ", cutoff, " chord, attenuation ", atten, ", order ", order, "; the mesh follows the outline; threads ", Threads.nthreads())
it0 = 0; a = a0; t0 = time()
if haskey(kv, "start")
    r = deserialize(joinpath(OUT, kv["start"])); it0 = r.it; a = r.a
    nd = haskey(r, :nodes) ? r.nodes : mesh_for(r.px, r.py)
    PARAM_SPLINE && (nd = spline_restart(r, nd))                                           # param=spline: the stored curve, or one fitted to the outline
    haskey(r, :mach) && (L0.mach = r.mach)                                                 # the state of a restart file is at its own Mach number
    (EN_ON && haskey(r, :entrips) && all(isfinite, r.entrips)) && en_set!(L0.cond, r.entrips)   # trans=en: the restart file's trips
    L = lin_on_nodes(L0, nd); x = copy(r.x); alpha = r.alpha; set_alpha!(L, x, alpha)
    say("started from ", kv["start"], " (iteration ", it0, "); residual there ", @sprintf("%.1e", worst(L, x)))
    if worst(L, x) > 1e-6 || abs(loads(L, x)[1] - CLT) > 1e-6
        L, x, _, _ = trimmed_flow(L0, nd, x, alpha); alpha = L.alpha
    end
else
    # remesh=false: the job's own mesh (coarsened to the working level) is the working mesh; no rebuild, so the job's state is
    # a converged start on exactly this mesh (used for the Mach 0.8 case, whose Newton start is less forgiving)
    REMESH = get(kv, "remesh", "true") == "true"
    px0, py0 = outline_of(L0.nodes); px0, py0, s0 = rescale_chord(px0, py0)
    nd = REMESH ? mesh_for(px0, py0) : L0.nodes
    say(@sprintf("mesh rebuilt from the job's outline (%d points): its surface nodes lie up to %.1e chord from the job's (they slide along the same curve)", length(px0),
        maximum(hypot.(nd.X[:, 1] .- L0.nodes.X[:, 1], nd.Y[:, 1] .- L0.nodes.Y[:, 1]))))
    PARAM_SPLINE && (nd = spline_start(nd))                    # param=spline: the design curve fitted, the surface nodes moved onto it
    # startconv=false (29 Nov 2026, opt-in; default true, unchanged): the job's marched state is trimmed without a direct Newton
    # convergence first (each one is an LU of the full mesh, several minutes on 197k; the march already reached about 2e-8 of cold)
    L, x, _, _ = trimmed_flow(L0, nd, copy(x_job), L0.alpha; conv=get(kv, "startconv", "true") == "true"); alpha = L.alpha
end
MACH = num("mach", L.mach)
if abs(MACH - L.mach) > 1e-12                                # the Mach number of the problem differs from the state's: continuation, then trim
    say(@sprintf("Mach number: %.4f asked, the starting state is at %.4f; continuation at the job's Reynolds number", MACH, L.mach))
    x = mach_continuation!(L, x, MACH)
    L, x, _, _ = trimmed_flow(L, L.nodes, x, L.alpha); alpha = L.alpha
    isfile(joinpath(OUT, "history.csv")) && filesize(joinpath(OUT, "history.csv")) > 0 && error("this folder already holds a history at another Mach number: use a new tag")
    rm(joinpath(OUT, @sprintf("iter_%02d.jls", it0)); force=true)          # the start file is rewritten below with the state at the new Mach number
end
if EN_ON                                                     # (4 Dec 2026) trans=en: the start's flow and trips to their fixed point
    tq_ = time()
    fp_ = en_fixed_point(L, x, (Lc, xc) -> try
            r_ = trimmed_flow(Lc, Lc.nodes, xc, Lc.alpha); (r_[1], r_[2], r_[3], r_[4])
        catch err
            say("      start: ", sprint(showerror, err)[1:min(end, 160)]); nothing
        end; label="start: ")
    fp_ === nothing && error("trans=en: the start's flow and trips did not reach their fixed point")
    L, x = fp_[1], fp_[2]; alpha = L.alpha; EN_CUR[] = en_trips(L.cond)
    say(@sprintf("start: e^N transition upper %.5f, lower %.5f (Ncrit %.2f, %d passes, %.0f s)", EN_CUR[]..., EN_NCRIT, fp_[5], time() - tq_))
end
px, py = outline_of(L.nodes)                                 # the outline IS the working mesh's surface nodes (the step is defined on them)
cl, cd = loads(L, x); th0 = max_thickness(px, py); rm0 = range_min(px, py)
firstfile = joinpath(OUT, "iter_00.jls")
TMIN = haskey(kv, "tmin") ? num("tmin", 0.12) : haskey(kv, "thickness") ? num("thickness", 0.12) : (it0 > 0 && isfile(firstfile)) ? deserialize(firstfile).thickness : th0.t
# ---- the further bounds: their values need the seed (the first outline of this folder, or the current one) --------------------------
seedfile = (it0 > 0 && isfile(firstfile)) ? deserialize(firstfile) : nothing
seedx, seedy = seedfile === nothing ? (px, py) : (seedfile.px, seedfile.py)
for item in split(get(kv, "spars", ""), ','; keepempty=false)
    p_ = split(item, ':'); xs_ = parse(Float64, p_[1])
    push!(STATIONS, (x=xs_, b=length(p_) > 1 ? parse(Float64, p_[2]) : num("sparfrac", 1.0) * thickness_at(seedx, seedy, xs_).t, name=@sprintf("spar at x/c %.3f", xs_)))
end
if haskey(kv, "rle")
    RLE = kv["rle"] == "seed" ? num("rlefrac", 1.0) * nose_radius(seedx, seedy) : num("rle", 0.0)
    push!(STATIONS, (x=XLE, b=sqrt(8 * XLE * RLE), name=@sprintf("nose radius %.5f (thickness at x/c %.4f)", RLE, XLE)))
end
AMIN = haskey(kv, "area") ? (kv["area"] == "seed" ? num("areafrac", 1.0) * area_of(seedx, seedy) : num("area", 0.0)) : 0.0
cm = CM_ON ? cm_total(L, x) : NaN; setq!(L, x)
if CM_ON
    CMMIN = kv["cmmin"] == "seed" ? (seedfile !== nothing && haskey(seedfile, :cm) && isfinite(seedfile.cm) ? seedfile.cm : cm) - num("cmmargin", 0.0) : num("cmmin", 0.0)
end
clm = (value=NaN, astall=NaN, age=0)
if CLMAX_ON
    STALL_RE = num("stall_re", Float64(cond["Re"])); jx_start()
    r_ = jx_clmax([(px, py)]; a0=10.0, a1=22.0)[1]; clm = (value=r_[1], astall=r_[2], age=0)
    isfinite(clm.value) || error("JXfoil gave no maximum lift for the starting outline (see ", JXDIR, ")")
    if kv["clmax"] == "seed"
        s_ = (seedfile !== nothing && haskey(seedfile, :clmax) && isfinite(seedfile.clmax)) ? seedfile.clmax : seedfile === nothing ? clm.value : jx_clmax([(seedx, seedy)]; a0=10.0, a1=22.0)[1][1]
        CLMAX_MIN = num("clmaxfrac", 1.0) * s_
    else
        CLMAX_MIN = num("clmax", 0.0)
    end
end
# (2 Dec 2026) leading-edge stall: the bounds from their references and the start's values
"A reference airfoil's points for pdr/sharpref: naca:<t> (the symmetric 4-digit section, closed edge, cosine spacing) or a coordinates file."
function ref_points(a)
    startswith(a, "naca:") || return ref_outline(a)
    t = parse(Float64, a[6:end]); xs = [0.5 * (1 - cos(pi * i / 200)) for i in 0:200]; yt = naca_thickness.(t, xs) ./ 2
    vcat(reverse(xs), xs[2:end]), vcat(-reverse(yt), yt[2:end])
end
if PDR_ON || SHARP_ON
    (PDR_ON && !CLMAX_ON) && jx_start()
    if SHARP_ON
        DY_MIN = haskey(kv, "dymin") ? num("dymin", 0.0) :
                 startswith(kv["sharpref"], "naca:") ? (t_ = parse(Float64, kv["sharpref"][6:end]); (naca_thickness(t_, 0.06) - naca_thickness(t_, 0.0015)) / 2) :
                 le_sharpness(ref_points(kv["sharpref"])...)
    end
    DYNOW[] = le_sharpness(px, py)
    if PDR_ON
        p_ = jx_pdr([(px, py)])[1]; PDNOW[] = p_[1]
        isfinite(p_[1]) || error("the pressure difference rule gave no value for the starting outline (see ", JXDIR, ")")
        v_ = kv["pdr"]
        PDR_MIN = v_ == "seed" ? (seedfile === nothing ? p_[1] : jx_pdr([(seedx, seedy)])[1][1]) :
                  tryparse(Float64, v_) !== nothing ? parse(Float64, v_) : jx_pdr([ref_points(v_)])[1][1]
        isfinite(PDR_MIN) || error("the pressure difference rule gave no value for the reference ", v_)
    end
    say(@sprintf("leading-edge stall: pressure difference rule (Valarezo and Chin 1994: the inviscid lift where Cp_TE - Cp_min reaches %.2f) %s; sharpness dy (DATCOM, thickness form) %s",
        PDR_DCP, PDR_ON ? @sprintf(">= %.4f (key pdr=%s), now %.4f", PDR_MIN, kv["pdr"], PDNOW[]) : "not bounded",
        SHARP_ON ? @sprintf(">= %.4f %% chord (%s), now %.4f %%", 100DY_MIN, haskey(kv, "dymin") ? "dymin" : "sharpref=" * kv["sharpref"], 100DYNOW[]) : @sprintf("not bounded, now %.4f %%", 100DYNOW[])))
end
if SEP_ON                                                                                   # (2 Dec 2026) the off-design separation point
    (!CLMAX_ON && !PDR_ON) && jx_start()
    s_ = jx_sep([(px, py)])[1]; SEPNOW[] = s_[1]
    isfinite(s_[1]) || error("the separation sensor gave no value for the starting outline (", s_[3], "; see ", JXDIR, ")")
    say(@sprintf("off-design separation (Abdul-Kaiyoom et al. 2024): sensor of the upper surface <= %.4f at C_L %.3f, Re %.3e, Ncrit %.2f (JXfoil, incompressible), eps %.1e; now %.5f at %.3f deg",
        SEP_MAX, SEP_CL, SEP_RE, SEP_NCRIT, SEP_EPS, SEPNOW[], s_[2]))
end
if CTRL_ON                                                                                  # (2 Dec 2026) control power: targets and limits
    (!CLMAX_ON && !PDR_ON && !SEP_ON) && jx_start()
    CTRL_N > 0 && (JXU[] = jx_params(SPL[]; n=CTRL_N))
    cx_, cy_ = ctrl_outline(SPL[])
    say(@sprintf("control power: JXfoil outline of %d nodes (%s)", length(cx_), CTRL_N > 0 ? @sprintf("the design curve at fixed parameters, %d intervals per surface cosine-spaced in x/c", CTRL_N) : "the mesh's surface nodes"))
    ccl = haskey(kv, "ctrlcl") ? parse.(Float64, split(kv["ctrlcl"], ',')) : Float64[]
    csep = haskey(kv, "ctrlsep") ? parse.(Float64, split(kv["ctrlsep"], ',')) : Float64[]
    ids = [isempty(ccl) ? jx_submit(cx_, cy_, string("ctrlref ", CTRL_RE, " ", CTRL_NCRIT, " ", CTRL_HINGE, " ", d, " ", CTRL_FACTOR, " ", CTRL_EPS, " ",
           d > 0 ? 1 : 2, " ", CTRL_KIND)) : "" for d in CTRL_DELTAS]
    for (k, d) in enumerate(CTRL_DELTAS)
        side = d > 0 ? 1 : 2
        if isempty(ccl)
            p = split(jx_collect(ids[k])[1]); cl_ = parse(Float64, p[1]); l_ = parse(Float64, p[2])
            say(@sprintf("control power %+.1f deg (hinge x/c %.3f): the seed's extreme C_L %+.4f at %+.2f deg (%s, %s dropped); target %.4f x extreme = %+.4f, its %s separation %s %.5f (%s)",
                d, CTRL_HINGE, parse(Float64, p[3]), parse(Float64, p[4]), p[5], p[7], CTRL_FACTOR, cl_, side == 1 ? "upper" : "lower", CTRL_KIND, l_, p[6]))
            isfinite(l_) || error("control power ", d, " deg: no reference value (", p[6], "; see ", JXDIR, ")")
        else
            cl_ = ccl[k]; l_ = csep[k]
            say(@sprintf("control power %+.1f deg (hinge x/c %.3f): target C_L %+.4f, %s separation %s <= %.5f (keys ctrlcl, ctrlsep)", d, CTRL_HINGE, cl_, side == 1 ? "upper" : "lower", CTRL_KIND, l_))
        end
        push!(CTRL, (delta=d, side=side, cl=cl_, lmax=l_, now=Ref(l_), slope=Ref(0.0), name=@sprintf("control power %+.0f deg", d),
                     pmin=Ref(NaN), pnow=Ref(NaN), pslope=Ref(0.0), pname=@sprintf("leading-edge stall %+.0f deg", d)))
    end
    if CTRL_PDR > 0                                                                        # (2 Dec 2026, Amendment 3) the rule's references
        pref = haskey(kv, "ctrlpdrref") ? parse.(Float64, split(kv["ctrlpdrref"], ',')) : Float64[]
        idp = isempty(pref) ? [jx_submit(cx_, cy_, ctrl_ppar(c)) for c in CTRL] : String[]
        for (k, c) in enumerate(CTRL)
            if isempty(pref)
                rp_ = ctrl_parse(jx_collect(idp[k])); isfinite(rp_.value) || error(c.pname, ": no reference value (", rp_.status, ")")
                c.pmin[] = rp_.value; c.pnow[] = rp_.value
                say(@sprintf("%s: pressure difference rule (dcrit %.2f, suction side ahead of x/c %.2f): the start outline's lift %.5f at %+.3f deg (%s): the bound",
                    c.pname, CTRL_PDR, CTRL_PDRX, rp_.value, rp_.alpha, rp_.status))
            else
                c.pmin[] = pref[k]; c.pnow[] = pref[k]
                say(@sprintf("%s: pressure difference rule (dcrit %.2f, suction side ahead of x/c %.2f): lift >= %.5f (key ctrlpdrref)", c.pname, CTRL_PDR, CTRL_PDRX, pref[k]))
            end
        end
    end
end
say(@sprintf("problem: minimise C_D at C_L %.4f, Mach %.4f, Reynolds number %.3e, chord 1; maximum thickness >= %.6f; ", CLT, L.mach, Float64(cond["Re"]), TMIN),
    ENVT > 0 ? (isempty(REF_TX) ? @sprintf("thickness >= %.4f times the thickness of the symmetric NACA section of thickness %.4f (closed edge)", ENVF, ENVT) :
                                  @sprintf("thickness >= the thickness of the reference airfoil %s (largest %.4f)", REFAF, ENVT)) *
                (isempty(REFAF) ? "" : haskey(kv, "thickref") ? " (key thickref: the thickness reference " * REFAF * ")" : " (key refairfoil: the reference airfoil; with param=spline it also gives the smallest radius of curvature)") *
               @sprintf(" from x/c %.3f to %.3f (%.6f at x/c 0.30, %.6f at %.3f; margin now %.6f at %.3f)",
                        XA, XB, floor_at(0.30), floor_at(XB), XB, envelope_min(px, py)...) *
        (NOSET > 0 ? @sprintf("; at the nose blended into the NACA section of thickness %.4f, weight exp(-(x/%.3f)^2) (floor %.6f at x/c 0.01, %.6f at 0.03, %.6f at 0.1)",
                        NOSET, NOSEX, floor_at(0.01), floor_at(0.03), floor_at(0.1)) : "") :
               @sprintf("thickness >= %.6f from x/c %.3f to %.3f", TLOC, XA, XB))
say("   further lower bounds: ", isempty(STATIONS) ? "no spar or nose station" : join([@sprintf("%s: thickness >= %.6f (now %.6f)", s_.name, s_.b, thickness_at(px, py, s_.x).t) for s_ in STATIONS], "; "),
    AMIN > 0 ? @sprintf("; area >= %.6f (now %.6f)", AMIN, area_of(px, py)) : "", CM_ON ? @sprintf("; C_m about x/c %.2f >= %.6f (now %.6f)", XM, CMMIN, cm) : "",
    CLMAX_ON ? @sprintf("; low-speed C_L max (JXfoil, Re %.2e, Ncrit %.0f) >= %.4f (now %.4f at %.2f deg)", STALL_RE, STALL_NCRIT, CLMAX_MIN, clm.value, clm.astall) : "",
    "; step: ", METHOD, ", ", STEPRULE)
if BUFFET_ON
    say(@sprintf("   buffet bound: growth rate of the buffet mode at the design incidence + %.3f deg not above %+.4f U/c (finite differences over %.1e chord, %s; %d workers)", BUF_MARGIN, BUF_MAX, BUF_H, BUF_DIFF, BUF_W))
    buffet_start!(L, x, alpha)
end
say(@sprintf("start: leading edge x %.2e, maximum thickness %.6f chord at x/c %.4f; smallest thickness of the range %.6f at x/c %.3f; smallest thickness over x/c 0.02 to 0.99 %.6f at %.3f", leading_edge_x(px, py), th0.t, th0.x, rm0[1], rm0[2], min_thickness(px, py)[1], min_thickness(px, py)[2]))
say(@sprintf("iteration %2d: C_D %.8f  C_L %.9f  alpha %.5f deg  thickness %.6f  residual %.1e  (%.0f s)", it0, cd, cl, alpha, th0.t, worst(L, x), time() - t0))
if MP_ON                                                                                    # (2 Dec 2026; 10 Dec: any number of points, each with its lift) the other points of the objective
    say("multipoint: objective ", @sprintf("%.2f C_D(Mach %.4f, C_L %.4f)", 1 - MP_WSUM, L.mach, CLT), join([@sprintf(" + %.2f C_D(Mach %.4f, C_L %.4f)", p.w, p.mach, ptcl(p)) for p in MPTS]),
        "; each point by Mach continuation from the design point's state at its incidence, then trimmed to its lift")
    MP[] = Any[]
    for (k, p) in enumerate(MPTS)
        tm = time(); L2 = lin_on_nodes(L, L.nodes); x2 = copy(x); set_alpha!(L2, x2, alpha)
        x2 = mach_continuation!(L2, x2, p.mach)
        L2, x2, cl2, cd2 = trimmed_flow(L2, L2.nodes, x2, L2.alpha; conv=false, target=ptcl(p))
        if abs(cl2 - ptcl(p)) >= max(TRIMTOL, 1e-6)
            # (10 Dec 2026, development notes 148) the Newton-path trim of opt_mp_rae's point 2 used its 12 cycles and stopped at C_L
            # 0.823998601 (target 0.824). Only where the check below would refuse: one bordered chord iteration on this state's
            # factorisation (the trials' path), started at the tangent's incidence, then the same check.
            tq = time(); J2, _ = jacobian(L2, x2; verbose=false); F2 = direct_lu(J2); Ga2, cla2, _ = alpha_partials(L2, x2); gl2, _ = load_gradient(L2, x2)
            dcl2 = cla2 + dot(gl2, -(F2 \ Ga2)); trq = Float64[]
            rq = bordered_solve(L2, L2.nodes, x2, L2.alpha + (ptcl(p) - cl2) / dcl2, F2, Ga2, gl2, cla2; trace=trq, wfloor=1e-5, clt=ptcl(p))
            say(@sprintf("      (%s: the trim ended at C_L %.9f; chord iteration from %.5f deg: %s; %.0f s)", ptname(k), cl2, L2.alpha,
                rq === nothing ? "did not converge" : @sprintf("%d passes to C_L %.9f at %.5f deg, residual %.1e", rq[5], rq[3], rq[1].alpha, worst(rq[1], rq[2])), time() - tq))
            rq === nothing || ((L2, x2, cl2, cd2) = (rq[1], rq[2], rq[3], rq[4]))
        end
        abs(cl2 - ptcl(p)) < max(TRIMTOL, 1e-6) || error(@sprintf("%s: the trim ended at C_L %.9f", ptname(k), cl2))
        push!(MP[], (L=L2, x=x2, alpha=L2.alpha, cl=cl2, cd=cd2, gr=nothing))
        say(@sprintf("multipoint start, %s: C_D %.8f at %.5f deg, C_L %.9f, residual %.1e (%.0f s)", ptname(k), cd2, L2.alpha, cl2, worst(L2, x2), time() - tm))
    end
    J_START[] = mpobj(cd, [m.cd for m in MP[]])
    say(@sprintf("multipoint start: C_D %.8f at the design point (Mach %.4f, %.5f deg); objective %.8f", cd, L.mach, alpha, J_START[]))
end
hio = open(joinpath(OUT, "history.csv"), "a"); newhistory = filesize(joinpath(OUT, "history.csv")) == 0
newhistory && println(hio, "iteration,CD,CL,alpha_deg,thickness,thickness_x,step_max_displacement,predicted_dCD,actual_dCD,trials,path,seconds,thickness_range_min,thickness_smallest,thickness_smallest_x,thickness_range_min_x,CM,CLmax_low_speed,area,nose_radius" * (BUFFET_ON ? ",buffet_growth_rate,buffet_St,buffet_alpha_deg" : "") * (MP_ON ? join([",CD_point$(k + 1),alpha_point$(k + 1)_deg" for k in eachindex(MPTS)]) * ",objective" : ""))
"(param=spline) The record of an iteration with the design curve added; unchanged otherwise."
spline_merge(nt) = PARAM_SPLINE ? merge(nt, (spline=spline_record(),)) : nt
save_iter(it, L, x, alpha, cl, cd, a) = ((qx, qy) = outline_of(L.nodes); serialize(joinpath(OUT, @sprintf("iter_%02d.jls", it)),
    spline_merge((; it, px=qx, py=qy, nodes=L.nodes, x, alpha, cl, cd, a, thickness=max_thickness(qx, qy).t, mach=L.mach, tmin=TMIN, t95=TLOC, x95=XB, xa=XA,
       stations=[(s_.x, s_.b, s_.name) for s_ in STATIONS], amin=AMIN, cmmin=CMMIN, cm=cm, clmax_min=CLMAX_MIN, clmax=clm.value, envt=ENVT, envf=ENVF, noset=NOSET, nosex=NOSEX, refairfoil=REFAF, entrips=EN_CUR[]))))
if newhistory                                                # the first record of this folder (a fresh start, or a start from another run's file)
    println(hio, join((it0, cd, cl, alpha, th0.t, th0.x, 0.0, 0.0, 0.0, 0, "start", round(time() - t0; digits=1), rm0[1], min_thickness(px, py)..., rm0[2], cm, clm.value, area_of(px, py), nose_radius(px, py)), ",") * (BUFFET_ON ? buffet_columns() : "") * (MP_ON ? join([@sprintf(",%.8f,%.5f", m.cd, m.alpha) for m in MP[]]) * @sprintf(",%.8f", J_START[]) : "")); flush(hio)
    isfile(joinpath(OUT, @sprintf("iter_%02d.jls", it0))) || save_iter(it0, L, x, alpha, cl, cd, a)
end
cd_start = haskey(kv, "start") && isfile(joinpath(OUT, "iter_00.jls")) ? deserialize(joinpath(OUT, "iter_00.jls")).cd : cd
drops = Float64[]
cgstate = nothing; afail = Inf; failage = 99; alast = a                 # the conjugate-direction record; the last step size at which the chord iteration failed
# fdcheck (param=spline): the design gradient against finite differences at the start, then stop (opt_spline.jl)
if PARAM_SPLINE && haskey(kv, "fdcheck")
    spline_fdcheck(L, x, alpha); say("END fdcheck"); close(hio); close(logio); exit(0)
end

# ---- enfdcheck (11 Dec 2026, W1.11; development notes section 155) ------------------------------------------------------------------------
# enfdcheck=<list> (opt-in; param=spline and trans=en; nothing changes without the key): at the start, the design gradient of the
# free-transition route against central differences of RE-CONVERGED FIXED POINTS OF FLOW AND TRIPS at fixed incidence, then stop.
# The list: control point numbers and/or "alpha" (e.g. enfdcheck=12,8,alpha). Steps: enfdh (5e-5 chord; a control point moved along
# its design direction without the chord rescale, as fdcheck does) and enfda (0.005 deg), each times every factor of enfdsteps (1,4);
# with the factors 1 and 4 also D* = (16 D(h) - D(4h)) / 15 and every ratio against it. Why: the installed fdcheck (spline_fdcheck)
# differences flows whose trips stay frozen at the base's (bordered_solve with L's trips, no reading), which is not the coupled problem
# that the coupled gradient (en_adjoint_fix!) differentiates. Quantities: C_L and C_D at fixed incidence; the drag at fixed lift
# g = dC_D/dz - (dC_D/dalpha / dC_L/dalpha) dC_L/dz, its differences composed from the incidence's (with the gradient's incidence ratio,
# marked, when alpha is not listed); the trips (descriptive). Flows: chord iterations of F(q) = R(q, t(q)), t(q) the e^N reading of q
# with the trip field rebuilt every pass, preconditioned by the coupled matrix J + U V' of the base state (its LU and the route's U and
# V, inverted by Sherman-Morrison-Woodbury), until the largest of the six residuals over cold is below enfdtol (1e-11) and the trips move
# by less than enfdttol (1e-10 chord) in a pass, or, with the same trip test, the residual is below 1e-10 and has not halved in five
# passes (stagnation, marked per flow and per row); then two more passes, whose last change of C_L, C_D and the trips is the flow's
# convergence error, the last pass re-tested against the test first met (else the flow is not converged; enfdits: at most 80). The
# base state is first brought to the same fixed point (the route settles its trips to entol only) and the gradient is the route's own
# gradients(...; xy=true) there. enfdfrozen=true (default): also the flows at the first step with the trips frozen at the base's (plain
# chord iterations), for the coupling's share s = (D_coupled - D_frozen) / D_coupled. Every flow is logged; the values are written to
# opt/<tag>/enfdcheck.jls. Review of 11 Dec (REVIEW_W111_ENFDCHECK.md): M1 the drag-at-fixed-lift rows carry the incidence flows'
# flags too; L1 L2 above; L3 enfdsteps sorted, factor 1 required; L4 floors as bordered_chord's; L5 the file carries the incidence,
# the tolerances and per-row stagnation. Known limits: "trips active" is the reading rule and range per flow, |dR/dt| > 0 is seen at the
# base only (the coupling line); a flow that settles on another crossing under the same rule label is seen only in the h/4h trip rows.
# (W1.11b, development notes 156; review REVIEW_W111B_ENFDCONT.md) enfdguard=<factor> (default 1e3): a flow is stopped as diverged when its
# residual over cold exceeds the factor times its first pass's; it governs the base solve and the frozen flows too. enfdcont=1 (default
# 0): each coupled flow of a larger step starts from the converged flow of the next smaller step of the same variable and sign (from the
# base if that one failed; frozen flows always from the base); continued flows are marked in the log, and the file's tol records both
# keys. A continued convergence shows a fixed point on the branch connected to the smaller step, not that the base-started iteration
# reaches it, nor that it is unique.
"""(enfdcheck) The route's coupling matrices at (L, x) with L's trips, formed as en_adjoint_fix! forms them: U = dR/dt (central
differences of the residual with the trip field rebuilt, step enh) and V = dt/dq (the reading against each wall face's Cp, central
differences, carried to the first-row density and temperature of the wall cells). Leaves L's trips and state as they were."""
function enfd_coupling(L, x)
    cond = L.cond; t = en_trips(cond); N = length(x); s = L.s; nvl = nv(L)
    U = zeros(N, 2)
    for k in 1:2
        tp = collect(t); tp[k] += EN_H; tm = collect(t); tm[k] -= EN_H
        en_set!(cond, Tuple(tp)); Rp = residual(lin_on_nodes(L, L.nodes), x)
        en_set!(cond, Tuple(tm)); Rm = residual(lin_on_nodes(L, L.nodes), x)
        U[:, k] = (Rp .- Rm) ./ (2EN_H)
    end
    en_set!(cond, t); setq!(L, x)
    w = en_wall(L, x); nf = length(w.x); g = s.g; hc = 1e-5
    cs2 = Float64(M._gas_cs2(Float64)); qinf = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2)
    V = zeros(N, 2)
    for k in 1:nf
        c = copy(w.cp); c[k] += hc; rp = en_of(L, w; cp=c); c[k] -= 2hc; rm = en_of(L, w; cp=c)
        i = s.NIW + k; rho = Float64(s.rho[i+g, g+1]); T = Float64(s.T[i+g, g+1]); kr = 1 + nvl * (i - 1); kt = 4 + nvl * (i - 1)
        for (m, d) in ((1, (rp.upper - rm.upper) / (2hc)), (2, (rp.lower - rm.lower) / (2hc)))
            V[kr, m] = d * cs2 * T / qinf; V[kt, m] = d * rho * cs2 / qinf
        end
    end
    U, V
end
"(enfdcheck) The chord iteration's matrices at the base: the LU Fl, U, V, Y = (Fl solved against each column of U) and K = I + V'Y."
enfd_context(Fl, U, V) = (Y = hcat(Fl \ U[:, 1], Fl \ U[:, 2]); (Fl=Fl, U=U, V=V, Y=Y, K=[1.0 0.0; 0.0 1.0] .+ V' * Y))
"""(enfdcheck) The fixed point of flow and trips at fixed incidence alpha on the mesh nd, from the state x0 with the trips t0 (frozen=true:
the flow alone, the trips held at t0), by chord iterations preconditioned with the base's coupled matrix C (enfd_context; frozen: its
LU alone); the stopping rule is the key's. Returns (ok, L, x, cl, cd, t, how, w6, passes, stagnated, dcl, dcd, dt, seconds).
(W1.11e) The installed enfd_solve's body, renamed; enfd_solve below dispatches on enfdsolve (chord: this function, as installed)."""
function enfd_chord(Lb, nd, x0, alpha, t0, C; frozen=false)
    tq = time(); cond = Lb.cond; t = t0; how = ("held", "held"); en_set!(cond, t)
    L = lin_on_nodes(Lb, nd); x = copy(x0); set_alpha!(L, x, alpha)
    nvl = nv(L); nc = nvl * ncell(L)
    floor5 = 1e-3 * minimum(view(x0, 5:nvl:nc)); floor6 = nvl == 7 ? -Inf : 1e-3 * minimum(view(x0, 6:nvl:nc))   # bordered_chord's floors (none on AFT's 6th)
    hist = Float64[]; clp = NaN; cdp = NaN; tp = (NaN, NaN); extra = -1; stag = false
    fail(why) = (say("         (enfdcheck flow: ", why, ")");
        (ok=false, L=L, x=x, cl=NaN, cd=NaN, t=t, how=how, w6=isempty(hist) ? NaN : hist[end], passes=length(hist), stagnated=stag, dcl=NaN, dcd=NaN, dt=(NaN, NaN), seconds=time() - tq))
    try
        for it in 0:ENFD_ITS
            if !frozen
                r = en_read(L, x); tn = (r.upper, r.lower); how = (r.how_upper, r.how_lower)
                if tn != t                                                          # the trip field of the new reading
                    t = tn; en_set!(cond, t); L = lin_on_nodes(L, nd); set_alpha!(L, x, alpha)
                end
            end
            R = residual(L, x); cl, cd = loads(L, x)
            rn = collect(residual_norms(L, R)) ./ REF; w6 = maximum(v for v in rn if isfinite(v)); push!(hist, w6)
            dcl = cl - clp; dcd = cd - cdp; dtr = t .- tp; clp = cl; cdp = cd; tp = t
            if extra < 0
                tmov = frozen || maximum(abs.(dtr)) < ENFD_TTOL                            # the trip test, for stagnation too (review L1)
                conv = w6 < ENFD_TOL && tmov
                stag = !conv && tmov && length(hist) > 5 && w6 < 1e-10 && w6 > 0.5 * hist[end-5]
                (conv || stag) && (extra = 0)
            else
                extra += 1
            end
            if extra == 2                                                                  # the last pass re-tested against the tolerance met (review L2)
                fin = w6 < (stag ? 1e-10 : ENFD_TOL) && (frozen || maximum(abs.(dtr)) < ENFD_TTOL)
                fin || say(@sprintf("         (enfdcheck flow: the last extra pass is outside the tolerance met: residual %.1e, trip change %.1e; not converged)", w6, frozen ? 0.0 : maximum(abs.(dtr))))
                return (ok=fin, L=L, x=x, cl=cl, cd=cd, t=t, how=how, w6=w6, passes=it, stagnated=stag, dcl=dcl, dcd=dcd, dt=dtr, seconds=time() - tq)
            end
            (isfinite(w6) && w6 < ENFD_GUARD * max(hist[1], 1e-9)) || return fail(@sprintf("diverged: residual %.1e after %d passes", w6, it))
            z = C.Fl \ R
            frozen || (z .-= C.Y * (C.K \ (C.V' * z)))                               # (J + U V')^-1 R by Sherman-Morrison-Woodbury
            x .-= z
            @inbounds for k in 5:nvl:nc; x[k] = max(x[k], floor5); x[k+1] = max(x[k+1], floor6); end
        end
    catch err
        return fail("stopped by an error: " * sprint(showerror, err)[1:min(end, 200)])
    end
    fail(@sprintf("not converged in %d passes (residual %.1e)", ENFD_ITS, hist[end]))
end
"""(enfdcheck) A coupled flow (frozen=false) or a frozen-trip flow, by the key enfdsolve: chord (default) the installed chord iteration
(enfd_chord), nested enfd_nested, fallback the chord iteration and, when it fails, enfd_nested from the same start. Frozen flows are
always the chord iteration's. target: the upper reading rule the nested solve looks for first (the base's, review W1.11e; "" the
start's); the chord iteration ignores it."""
function enfd_solve(Lb, nd, x0, alpha, t0, C; frozen=false, target="")
    (frozen || ENFD_SOLVE == "chord") && return enfd_chord(Lb, nd, x0, alpha, t0, C; frozen=frozen)
    ENFD_SOLVE == "nested" && return enfd_nested(Lb, nd, x0, alpha, t0, C; target=target)
    f = enfd_chord(Lb, nd, x0, alpha, t0, C)
    f.ok && return f
    say("         (enfdcheck flow: the chord iteration failed; the nested solve from the same start)")
    g = enfd_nested(Lb, nd, x0, alpha, t0, C; target=target)
    merge(g, (seconds=g.seconds + f.seconds, passes=g.passes + f.passes))
end
"""(enfdcheck, W1.11e, development notes 158) The fixed point of flow and trips as the root of the reduced problem G(t) = T(q(t)) - t in the two
trips: q(t) is the flow with the trips frozen at t (enfd_chord frozen, from the previous point's flow, with the LU of the context C;
when it fails, the Jacobian is formed with these trips at its last iterate (at its start state if it diverged) and the solve repeated
from there, at most twice per point, and that LU is kept), T(q) its e^N reading (en_read). The same discrete equations as the chord iteration (R(q, t) = 0 and t = T(q)), solved by block
elimination: dG/dt = -K, K = I + V'J^-1 U the Schur complement of the coupled matrix that the adjoint linearises (en_adjoint_fix!).
The upper reading is piecewise smooth: G_u falls with t_u on each rule's branch (N, separation) and jumps where the rule changes (158.1).
So the upper trip is solved branch by branch, from the target rule (the keyword target, the base's rule in en_fdcheck; else the start's,
the first point's): the bracket on the target rule is [largest t_u of that rule with G_u > 0, smallest above it with G_u < 0], cut at
the nearest point of another rule beyond the target rule's points (the branch's end, its hand-over). A branch is closed on its end
when its bracket has no sign change, its width is below 1e-10 chord (a hand-over bracket is bisected down to it: no bound on the
slope of G_u is assumed, review W1.11e condition 3; a root missed lies within 1e-10 of the jump), and both its ends, the rule's and
the hand-over, have the lower trip settled, |G_l| <= max(1e-3 |G_u|, enfdttol / 10): there the sign of G_u is not the lower trip's
(|K12 / K22| up to 500 against the base's 0.028) and the rule is read near the lower trip's fixed point (review 2(b): the points of
a bracket have different lower trips). An unsettled end of a closed bracket is evaluated again first, at its t_u with the lower trip
moved by its Newton row (G_l / K22), the old point superseded (logged); (re-review of v2, L4) that step keeps the end's own t_u exactly,
the 2e-3 cap applying to its lower trip only. A closed
branch has no fixed point before its hand-over: the search goes on with the rule beyond it (logged). When that rule was closed before,
its bracket is read again from all the points met (review condition 2): if it is open the search goes on there (a later piece of that
rule, beyond a piece of another rule with no root), and only if it is closed too the verdict is NO FIXED POINT in [a, b] at 1e-10
chord resolution (re-review of v2): [a, b] is ONE closed bracket, the one just closed if its rule's end and its hand-over point have
G_u of opposite signs (the reading jumps through G_u = 0 there), else the one read again if its pair has; both values are quoted with
their t_u; the other bracket is reported apart when it does not touch [a, b]; never a span covering both (it can cover ground crossed
only in 2e-3 steps). The verdict is local: a root on a piece narrower than the resolution next to the jump is not excluded (L1), nor a
fixed point outside the searched brackets. If neither pair has opposite signs, the search ends with "no fixed point found" (no jump
through G_u = 0 resolved), never NO FIXED POINT. While no point of the target rule has
been met, the steps are guarded by the latest point's rule's bracket, and a fixed point of another rule is accepted, its verdict saying
that the target branch was not met; once the target rule has a point, only points of the current target rule are accepted. A sign
change of G_u on one rule across a bracket that cannot be split in floating point (both ends settled) ends the search with "no fixed
point found" and both G_u (review case E3: a jump under one label, a root steeper than floating point resolves, or reading noise above
enfdttol (re-review L3); nothing there can be accepted). Steps:
dt = K^-1 G from the target rule's latest point, K starting from C.K and Broyden-updated between consecutive points of the same rules;
replaced by regula falsi with the Illinois halving (both ends of the target rule) or by bisection (an end at a hand-over) when the step
leaves the bracket or |G_u| has not halved in two steps, and by bisection when the bracket has not halved in three; the lower trip
follows the Newton row given the upper step; steps capped at 2e-3 chord from the target rule's latest point (the upper trip of an end
evaluated again excepted, L4). Accepted when |G| < enfdttol on both surfaces and the coupled
residual R(q, T(q)), the trip field rebuilt at the reading as the chord iteration's pass rebuilds it, is below enfdtol; or STAGNATED:
|G| < 10 enfdttol and that residual below 1e-10, |G| no longer halving over three points (the chord rule's factor 10 is on the residual
only; here it is on |G| too). The returned state is (q, T(q)), its loads those of q;
the last change (dcl, dcd, dt) is that of one chord pass from it with the context C (the chord rule's convergence-error estimate).
Returns enfd_chord's tuple plus outer (iterations), gres (|G| at the end), nref (LU re-formed) and verdict (a short string)."""
function enfd_nested(Lb, nd, x0, alpha, t0, C; target="")
    tq = time(); cond = Lb.cond; F = C.Fl; K = copy(C.K); t = [Float64(t0[1]), Float64(t0[2])]; xs = x0
    P = Any[]; rt = String(target); done = String[]; npass = 0; nref = 0; gh = Float64[]; how = ("held", "held"); Lr = Lb; xr = x0; prev = nothing
    slow = 0; widths = Float64[]; ends = (NaN, NaN); nkeep = (0, 0); brule = ""; redo = nothing; sup = nothing
    out(ok, L_, x_, cl, cd, T, w6, it, stag, dcl, dcd, dt, verdict) = (ok=ok, L=L_, x=x_, cl=cl, cd=cd, t=(T[1], T[2]), how=how, w6=w6, passes=npass,
        stagnated=stag, dcl=dcl, dcd=dcd, dt=dt, seconds=time() - tq, outer=it, gres=isempty(gh) ? NaN : gh[end], nref=nref, verdict=verdict)
    fail(why, it) = (say("         (enfdcheck nested: ", why, ")"); out(false, Lr, xr, NaN, NaN, t, NaN, it, false, NaN, NaN, (NaN, NaN), why))
    # the bracket of the upper trip on rule r: (lo, hi, G_u at lo, at hi (NaN at a hand-over end), lo at a hand-over, hi at a hand-over)
    function bracket(r)
        lo = -Inf; glo = NaN; hi = Inf; ghi = NaN; exlo = false; exhi = false
        for p in P; (p.rule == r && p.G[1] > 0 && p.t[1] > lo) && (lo = p.t[1]; glo = p.G[1]); end
        for p in P; (p.rule == r && p.G[1] < 0 && p.t[1] > lo && p.t[1] < hi) && (hi = p.t[1]; ghi = p.G[1]); end
        if isfinite(lo)
            for p in P; (p.rule != r && p.t[1] > lo && p.t[1] < hi) && (hi = p.t[1]; ghi = NaN; exhi = true); end
        elseif isfinite(hi)
            for p in P; (p.rule != r && p.t[1] < hi && p.t[1] > lo) && (lo = p.t[1]; glo = NaN; exlo = true); end
        end
        (lo, hi, glo, ghi, exlo, exhi)
    end
    # (review W1.11e, item 2(b)) a point whose lower trip is settled: the sign of its G_u is not the lower trip's (|G_l| <= max(1e-3 |G_u|,
    # enfdttol / 10): |K12 / K22| up to 500 against the base's 0.028), and its rule is read near the lower trip's fixed point
    settled(p) = abs(p.G[2]) <= max(1e-3 * abs(p.G[1]), 0.1 * ENFD_TTOL)
    # (review W1.11e, condition 3 and item 2(b)) is rule r's bracket closed on a hand-over? No sign change, bisected below 1e-10 chord (no
    # slope bound assumed), and both ends (the rule's end and the hand-over) settled. Returns (closed, an unsettled end to evaluate again)
    function closed(r, lo, hi, glo, ghi, exlo, exhi)
        ((exhi && isfinite(glo)) || (exlo && isfinite(ghi))) && hi - lo < 1e-10 || return (false, nothing)
        te, th = exhi ? (lo, hi) : (hi, lo)
        e1 = P[findlast(p -> p.rule == r && p.t[1] == te && (exhi ? p.G[1] > 0 : p.G[1] < 0), P)]; e2 = P[findlast(p -> p.rule != r && p.t[1] == th, P)]
        settled(e2) || return (false, e2)
        settled(e1) ? (true, nothing) : (false, e1)
    end
    # (re-review of v2, the required change) a closed bracket of rule r for the verdict: its interval, its rule's end te with G_u g, and its
    # hand-over point q (the point of another rule that closed() checked); what: "just closed" or "read again"
    cbr(r, lo, hi, glo, ghi, exhi, what) = (r=r, lo=lo, hi=hi, te=exhi ? lo : hi, g=exhi ? glo : ghi,
        q=P[findlast(p -> p.rule != r && p.t[1] == (exhi ? hi : lo), P)], what=what)
    cpair(c) = @sprintf("%s G_u %+.3e at %.12f, %s G_u %+.3e at %.12f", c.r, c.g, c.te, c.q.rule, c.q.G[1], c.q.t[1])
    # (re-review of v2, the required change and L1) NO FIXED POINT on ONE closed bracket where the reading jumps through G_u = 0 (its rule's
    # end and its hand-over point of opposite signs): the bracket just closed (c1) if its pair has them, else the bracket read again (c2);
    # never the span of both (it can cover ground the search crossed only in 2e-3 steps: the re-review's toys A1 and A4 hid a root there).
    # The other bracket is reported apart when it does not touch it. If neither pair has opposite signs no jump through G_u = 0 is
    # resolved: a failure verdict ("no fixed point found"), never NO FIXED POINT
    function nofp(c1, c2)
        jumps(c) = c.g * c.q.G[1] < 0
        j, o = jumps(c1) ? (c1, c2) : (c2, c1)
        jumps(j) || return @sprintf("no fixed point found: back to the %s rule, closed before and closed again, but no jump through G_u = 0 is resolved (the %s bracket %s, [%.12f, %.12f]: %s; the %s bracket %s, [%.12f, %.12f]: %s)",
            c2.r, c1.r, c1.what, c1.lo, c1.hi, cpair(c1), c2.r, c2.what, c2.lo, c2.hi, cpair(c2))
        string(@sprintf("NO FIXED POINT in [%.12f, %.12f] at 1e-10 chord resolution: the upper reading jumps through G_u = 0 there (%s)", j.lo, j.hi, cpair(j)),
            (o.lo <= j.hi && j.lo <= o.hi) ? "" : @sprintf("; also closed: the %s bracket %s, [%.12f, %.12f] (%s)", o.r, o.what, o.lo, o.hi, cpair(o)),
            "; a root on a piece narrower than the resolution next to the jump is not excluded, nor a fixed point outside the searched brackets")
    end
    try
        for it in 1:ENFD_NITS
            # (1) the flow with the trips frozen at t
            f = enfd_chord(Lb, nd, xs, alpha, (t[1], t[2]), (Fl=F,); frozen=true); npass += f.passes + 1; k = 0
            while !f.ok && k < 2
                # the Jacobian at the failed solve's last iterate when it did not diverge (158.1, cp 9: one formed at the start state
                # does not carry the flow there), else at the start state; the solve repeated from that iterate
                xj = (isfinite(f.w6) && f.w6 < 1e-4 && all(isfinite, f.x)) ? copy(f.x) : copy(xs)
                en_set!(cond, (t[1], t[2])); Ls = lin_on_nodes(Lb, nd); set_alpha!(Ls, xj, alpha)
                J, _ = jacobian(Ls, xj; verbose=false); F = direct_lu(J); J = nothing; k += 1; nref += 1
                f = enfd_chord(Lb, nd, xj, alpha, (t[1], t[2]), (Fl=F,); frozen=true); npass += f.passes + 1
            end
            f.ok || return fail(@sprintf("the flow with the trips frozen at %.10f / %.10f did not converge (residual %.1e)", t..., f.w6), it)
            # (2) its reading and G
            r = en_read(f.L, f.x); T = [r.upper, r.lower]; G = T .- t; how = (r.how_upper, r.how_lower); push!(gh, maximum(abs, G))
            sup === nothing || (filter!(p -> p !== sup, P); sup = nothing)     # an end evaluated again (review 2(b)): its old point superseded
            push!(P, (t=copy(t), G=copy(G), rule=how[1])); isempty(rt) && (rt = how[1])
            met = any(p -> p.rule == rt, P)                                    # a point of the target rule met (else: no target point yet)
            # (3) acceptance: |G| below the trip tolerance and the coupled residual at the reading below the flow tolerance; or STAGNATED,
            # |G| below 10 enfdttol and the coupled residual below 1e-10, |G| no longer halving over three points (the reading of a flow
            # converged to enfdtol carries an error, amplified on a steep branch: 158.2). Only a point of the current target rule, or any
            # point while no point of the target rule has been met (review W1.11e: the target is the base's rule)
            gst = length(gh) > 3 && gh[end] > 0.5 * gh[end-3]
            if (how[1] == rt || !met) && (gh[end] < ENFD_TTOL || (gst && gh[end] < 10 * ENFD_TTOL))
                en_set!(cond, (T[1], T[2])); Lr = lin_on_nodes(f.L, nd); xr = copy(f.x); set_alpha!(Lr, xr, alpha)
                R = residual(Lr, xr); wc = maximum(v for v in collect(residual_norms(Lr, R)) ./ REF if isfinite(v)); cl, cd = loads(Lr, xr)
                full = gh[end] < ENFD_TTOL && wc < ENFD_TOL
                stag = !full && gst && gh[end] < 10 * ENFD_TTOL && wc < 1e-10
                if full || stag
                    # one chord pass from the accepted state (context C): the convergence-error estimate, as the chord rule's last pass
                    nvl = nv(Lr); nc = nvl * ncell(Lr); x1 = copy(xr); z = C.Fl \ R; z .-= C.Y * (C.K \ (C.V' * z)); x1 .-= z
                    floor5 = 1e-3 * minimum(view(xr, 5:nvl:nc)); floor6 = nvl == 7 ? -Inf : 1e-3 * minimum(view(xr, 6:nvl:nc))
                    @inbounds for kk in 5:nvl:nc; x1[kk] = max(x1[kk], floor5); x1[kk+1] = max(x1[kk+1], floor6); end
                    r1 = en_read(Lr, x1); cl1, cd1 = loads(Lr, x1); setq!(Lr, xr)
                    vd = string("fixed point on the ", how[1], " branch", isempty(done) ? "" : string(" (beyond ", join(["the end of the " * d * " branch" for d in done], ", then "), ")"),
                        how[1] == rt ? "" : string(" (the target ", rt, " branch was not met)"), stag ? " (STAGNATED)" : "")
                    say(@sprintf("         (enfdcheck nested %d: trips %.10f / %.10f, flow %d passes; C_L %.12f C_D %.12f; reading %.10f (%s) / %.10f (%s): FIXED POINT, |G| %.1e, coupled residual %.1e%s; %s; one chord pass from it changes C_L %.1e C_D %.1e trips %.1e %.1e)",
                        it, t..., f.passes, cl, cd, T[1], how[1], T[2], how[2], gh[end], wc, stag ? " (STAGNATED)" : "", vd, cl1 - cl, cd1 - cd, r1.upper - T[1], r1.lower - T[2]))
                    return out(true, Lr, xr, cl, cd, T, wc, it, stag, cl1 - cl, cd1 - cd, (r1.upper - T[1], r1.lower - T[2]), vd)
                end
                say(@sprintf("         (enfdcheck nested: |G| %.1e, the coupled residual at the reading %.1e: not accepted, going on)", gh[end], wc))
            end
            # (4) the bracket on the target rule; a branch closed on its end without a sign change is exhausted (bisected below 1e-10, both
            # ends settled; an unsettled end is evaluated again first); on a return to a rule closed before, its bracket is read again
            lo, hi, glo, ghi, exlo, exhi = bracket(rt)
            while true
                ex, red = closed(rt, lo, hi, glo, ghi, exlo, exhi)
                red === nothing || (redo = red; say(@sprintf("         (enfdcheck nested: the %s bracket [%.12f, %.12f] is closed, but its end t_u %.12f (%s, G_u %+.3e) has the lower trip unsettled (G_l %+.3e): that end again with the lower trip on its Newton row)",
                    rt, lo, hi, red.t[1], red.rule, red.G[1], red.G[2])))
                ex || break
                q = P[findlast(p -> p.rule != rt && p.t[1] == (exhi ? hi : lo), P)]
                say(@sprintf("         (enfdcheck nested: the %s branch ends at t_u %.12f (%s beyond, %.1e away) with G_u %+.3e: no fixed point on it; on to the %s branch)",
                    rt, exhi ? lo : hi, q.rule, hi - lo, exhi ? glo : ghi, q.rule))
                c1 = cbr(rt, lo, hi, glo, ghi, exhi, "just closed")            # (re-review of v2) the bracket just closed, its hand-over q
                push!(done, rt); rt = q.rule
                lo, hi, glo, ghi, exlo, exhi = bracket(rt); widths = Float64[]
                if rt in done                                                  # condition 2: closed too, or a later piece of the rule
                    ex2, red2 = closed(rt, lo, hi, glo, ghi, exlo, exhi)
                    ex2 && return fail(nofp(c1, cbr(rt, lo, hi, glo, ghi, exhi, "read again")), it)
                    say(@sprintf("         (enfdcheck nested: back to the %s rule, closed before: its bracket from all points met, [%.12f%s, %.12f%s], is %s; going on)",
                        rt, lo, exlo ? " end" : "", hi, exhi ? " end" : "", red2 === nothing ? "open" : "closed with an end unsettled"))
                end
            end
            # (review E3) a sign change of G_u on one rule across a bracket that cannot be split in floating point, both ends settled: no
            # point of it can be accepted (a jump under one label, a root steeper than |G_u| / width, or (re-review L3) reading noise above
            # enfdttol); said now, not after enfdnits
            if isfinite(lo) && isfinite(hi) && !exlo && !exhi && !(lo < 0.5 * (lo + hi) < hi)
                e1 = P[findlast(p -> p.rule == rt && p.t[1] == lo && p.G[1] > 0, P)]; e2 = P[findlast(p -> p.rule == rt && p.t[1] == hi && p.G[1] < 0, P)]
                (settled(e1) && settled(e2)) && return fail(@sprintf("no fixed point found: G_u changes sign across [%.17g, %.17g], a bracket of the %s rule that cannot be split in floating point (G_u %+.3e / %+.3e): a jump through G_u = 0 under one rule label, a root on a branch steeper than %.1e, or reading noise above enfdttol", lo, hi, rt, glo, ghi, min(abs(glo), abs(ghi)) / (hi - lo)), it)
            end
            ib = findlast(p -> p.rule == rt, P); b = ib === nothing ? P[end] : P[ib]
            ib === nothing && ((lo, hi, glo, ghi, exlo, exhi) = bracket(b.rule))      # no target point yet: the latest rule's bracket guards the step
            say(@sprintf("         (enfdcheck nested %d: trips %.10f / %.10f, flow %d passes; C_L %.12f C_D %.12f; reading %.10f (%s) / %.10f (%s); G %+.3e %+.3e; %s bracket [%.10f%s, %.10f%s]%s)",
                it, t..., f.passes, f.cl, f.cd, T[1], how[1], T[2], how[2], G..., b.rule, lo, exlo ? " end" : "", hi, exhi ? " end" : "",
                ib === nothing ? string(" (no point of the target ", rt, " rule yet)") : ""))
            # (5) the step: K Broyden-updated from the last point of the same rules; Newton from the target rule's latest point; safeguards
            if prev !== nothing && prev.how == how
                dtv = t .- prev.t; dG = G .- prev.G; nn = dtv' * dtv
                nn > 0 && (K .+= ((.-dG) .- K * dtv) * dtv' ./ nn)
                (isfinite(K[1, 1]) && K[1, 1] > 1e-2 && abs(det(K)) > 1e-6) || (K = copy(C.K))   # a secant that lost the sign: back to the base's
            end
            slow = (length(gh) > 1 && abs(G[1]) > 0.5 * abs(prev.G[1])) ? slow + 1 : 0
            tn = b.t .+ K \ b.G; again = redo !== nothing
            if again                                                               # review 2(b): a closed bracket's unsettled end again
                tn = [redo.t[1], redo.t[2] + redo.G[2] / K[2, 2]]; sup = redo; redo = nothing
            elseif isfinite(lo) && isfinite(hi)
                b.rule == brule || (widths = Float64[]; brule = b.rule)                 # the widths of one rule's bracket only
                push!(widths, hi - lo)
                nkeep = (lo == ends[1] ? nkeep[1] + 1 : 0, hi == ends[2] ? nkeep[2] + 1 : 0); ends = (lo, hi)
                if length(widths) > 3 && widths[end] > 0.5 * widths[end-3]
                    tn[1] = 0.5 * (lo + hi)                                                       # the bracket has not halved in three steps
                elseif !(lo < tn[1] < hi) || slow >= 2
                    if exlo || exhi
                        tn[1] = 0.5 * (lo + hi)                                                   # an end at a hand-over: bisection
                    else
                        wl = glo * 0.5^nkeep[1]; wh = ghi * 0.5^nkeep[2]                          # regula falsi, Illinois: a kept end's G halved
                        tn[1] = lo + wl / (wl - wh) * (hi - lo)
                        (lo < tn[1] < hi) || (tn[1] = 0.5 * (lo + hi))
                    end
                end
                tn[2] = b.t[2] + (b.G[2] - K[2, 1] * (tn[1] - b.t[1])) / K[2, 2]               # the lower trip: the Newton row given the upper step
            end
            # steps capped at 2e-3 chord from the target rule's latest point; (re-review of v2, L4) not the upper trip of an end evaluated
            # again, which keeps that end's own t_u (on a return to a rule its latest point can be about 1e-2 away, and the superseded
            # point would be replaced by one at another t_u); its lower trip keeps the cap
            for m in (again ? (2,) : (1, 2)); abs(tn[m] - b.t[m]) > 2e-3 && (tn[m] = b.t[m] + 2e-3 * sign(tn[m] - b.t[m])); end
            prev = (t=copy(t), G=copy(G), how=how); t = tn; xs = f.x
        end
    catch err
        return fail("stopped by an error: " * sprint(showerror, err)[1:min(end, 200)], -1)
    end
    lo, hi, glo, ghi, exlo, exhi = bracket(rt)
    fail(@sprintf("no fixed point found in %d iterations (|G| %.1e at the last point; target rule %s%s)", ENFD_NITS, gh[end], rt,
        (isfinite(lo) && isfinite(hi)) ? @sprintf("; its bracket [%.12f%s, %.12f%s], width %.1e, G_u %+.3e / %+.3e", lo, exlo ? " end" : "", hi, exhi ? " end" : "", hi - lo, glo, ghi) : ""), ENFD_NITS)
end
"""(enfdcheck, review W1.11e) A fixed point with a surface on the separation rule (separation, separation_extrapolated) under enfdsolve
nested or fallback: marked, and never used for a gradient (en_fdcheck refuses such a base and marks such flows' rows). The default path
(chord) marks nothing."""
enfd_sepfp(f) = ENFD_SOLVE != "chord" && f.ok && any(h -> startswith(h, "separation"), f.how)
"""(enfdcheck) A flow's record without its workspace and state. (Review W1.11e) A flow of the nested solve (nested, or fallback after the
chord iteration failed) keeps outer, gres, nref and verdict, and usable (false at a separation-branch fixed point or without a fixed
point); so does a chord-iteration flow marked by enfd_sepfp. Any other flow keeps the installed record (fallback where the chord
iteration converges is the chord path's, field for field)."""
function enfd_rec(f)
    r = (ok=f.ok, cl=f.cl, cd=f.cd, t=f.t, how=f.how, w6=f.w6, passes=f.passes, stagnated=f.stagnated, dcl=f.dcl, dcd=f.dcd, dt=f.dt, seconds=f.seconds)
    hasproperty(f, :verdict) && return merge(r, (outer=f.outer, gres=f.gres, nref=f.nref, verdict=f.verdict, usable=f.ok && !enfd_sepfp(f)))
    enfd_sepfp(f) ? merge(r, (outer=0, gres=NaN, nref=0, verdict="the chord iteration's fixed point, on the separation rule", usable=false)) : r
end
enfd_active(f) = all(h -> h in ("N", "separation"), f.how) && all(v -> 0 < v < 1, f.t)
"(enfdcheck) A flow's log line. (Review W1.11e) A nested solve's flow prints its verdict (not NOT CONVERGED), iterations, |G| and LU count;
a separation-branch fixed point (enfd_sepfp) is marked. A chord-iteration flow's line is the installed one."
function enfd_line(f)
    nest = hasproperty(f, :outer) && f.outer != 0                     # the nested solve's (outer >= 1, or -1 when stopped by an error)
    s = @sprintf("C_L %.12f C_D %.12f, trips %.8f (%s) / %.8f (%s), residual %.1e after %d passes%s, last change C_L %.1e C_D %.1e trips %.1e %.1e, %s (%.0f s)",
        f.cl, f.cd, f.t[1], f.how[1], f.t[2], f.how[2], f.w6, f.passes, f.stagnated ? " (STAGNATED)" : "", f.dcl, f.dcd, f.dt...,
        f.ok ? (all(==("held"), f.how) ? "trips held" : enfd_active(f) ? "trips active" : "A TRIP NOT ACTIVE") : nest ? f.verdict : "NOT CONVERGED", f.seconds)
    nest && (s *= @sprintf("; nested solve: %s%d iterations, |G| %.1e, %d LU re-formed", f.ok ? f.verdict * ", " : "", f.outer, f.gres, f.nref))
    enfd_sepfp(f) && (s *= "; SEPARATION-BRANCH FIXED POINT: not used for a gradient")
    s
end
"""(enfdcheck) The check: the base to its fixed point, the route's gradient there, the flows, the table. See the key's comment."""
function en_fdcheck(L, x, alpha)
    S = SPL[]; fr = 2:ncp(S)-1; px, py = outline_of(L.nodes); t00 = time()
    hs = num("enfdh", 5e-5); ha = num("enfda", 0.005); steps_key = get(kv, "enfdsteps", "1,4")
    facs = sort(unique(parse.(Float64, split(steps_key, ','))))                              # ascending, so facs[1] is h (review L3)
    facs[1] == 1 || error("enfdcheck: enfdsteps must contain the factor 1 and no smaller one (", steps_key, ")")
    frozen_on = get(kv, "enfdfrozen", "true") == "true"; vars = String.(split(kv["enfdcheck"], ','))
    for v in vars
        (v == "alpha" || (tryparse(Int, v) !== nothing && parse(Int, v) in fr)) || error("enfdcheck: ", v, " is neither alpha nor a free control point (2 to ", ncp(S) - 1, ")")
    end
    step(v, f) = v == "alpha" ? f * ha : f * hs
    # 1. the base: flow and trips to their fixed point at the tolerance
    t_st = en_trips(L.cond); cl0, cd0 = loads(L, x); r0 = en_read(L, x)
    say(@sprintf("enfdcheck: start state C_L %.12f C_D %.12f at %.5f deg, residual %.1e; trips %.8f / %.8f, their reading %.8f (%s) / %.8f (%s); variables %s, steps %s x (%.1e chord, %.1e deg), tolerance %.0e and %.0e chord",
        cl0, cd0, alpha, worst(L, x), t_st..., r0.upper, r0.how_upper, r0.lower, r0.how_lower, join(vars, " "), join(facs, ","), hs, ha, ENFD_TOL, ENFD_TTOL))
    tb0 = time(); J0, _ = jacobian(L, x; verbose=false); U0, V0 = enfd_coupling(L, x); C0 = enfd_context(direct_lu(J0), U0, V0)
    b = enfd_solve(L, L.nodes, x, alpha, t_st, C0); J0 = nothing; C0 = nothing
    say("enfdcheck: base at the fixed point: ", enfd_line(b), @sprintf("; the trips moved %+.2e / %+.2e from the stored ones (%.0f s with the matrices)", (b.t .- t_st)..., time() - tb0))
    b.ok || error("enfdcheck: the base did not reach the fixed point of flow and trips")
    enfd_sepfp(b) && error("enfdcheck: the base's fixed point is on the separation rule (", b.how[1], " / ", b.how[2], "): no gradient is taken there (review W1.11e)")
    L, x = b.L, b.x; tb = b.t
    # 2. the route's gradient there
    tg = time(); gr = gradients(L, x; moment=CM_ON, xy=true); rat = gr.dDa / gr.dLa
    gL = alpha_grad_xy(S, gr.gxL, gr.gyL); gD = alpha_grad_xy(S, gr.gxD, gr.gyD)
    gG = alpha_grad_xy(S, gr.gxD .- rat .* gr.gxL, gr.gyD .- rat .* gr.gyL)                # as the optimiser forms its design gradient
    grad(v, q) = v == "alpha" ? (q == :L ? gr.dLa : q == :D ? gr.dDa : NaN) : (j = parse(Int, v) - 1; q == :L ? gL[j] : q == :D ? gD[j] : q == :G ? gG[j] : NaN)
    say(@sprintf("enfdcheck: the route's gradient at the base (%.0f s): dC_L/dalpha %+.8e, dC_D/dalpha %+.8e per deg; ", time() - tg, gr.dLa, gr.dDa),
        join([@sprintf("cp %s: dC_L %+.8e, dC_D %+.8e, drag at fixed lift %+.8e", v, grad(v, :L), grad(v, :D), grad(v, :G)) for v in vars if v != "alpha"], "; "))
    U, V = enfd_coupling(L, x); C = enfd_context(gr.Fl, U, V)
    say(@sprintf("enfdcheck: coupling at the base: |dR/dt| %.3e %.3e, |dt/dq| %.3e %.3e, K = I + V'J^-1 U = [%.4e %.4e; %.4e %.4e]", norm(U[:, 1]), norm(U[:, 2]), norm(V[:, 1]), norm(V[:, 2]), C.K...))
    # 3. the flows
    rec = Dict{Any,Any}()
    # a flow: from the base state and trips, or (enfdcont) from the converged flow `from`; returns its record and the full result
    function flow(v, f, sg, frozen; from=nothing)
        if v == "alpha"
            nd = L.nodes; a = alpha + sg * step(v, f)
        else
            j = parse(Int, v); e = sg * step(v, f); a = alpha
            P = copy(S.P); P[j, 1] += e * S.E[j, 1]; P[j, 2] += e * S.E[j, 2]; Q = S.B * P
            nd = deform(L.nodes, Q[2:end-1, 1] .- px[2:end-1], Q[2:end-1, 2] .- py[2:end-1])
        end
        fs = enfd_solve(L, nd, from === nothing ? x : from.x, a, from === nothing ? tb : from.t, C; frozen=frozen, target=b.how[1]); fq = enfd_rec(fs)
        say(@sprintf("enfdcheck: %s %s %s%.1e%s: ", frozen ? "frozen trips," : "flow and trips,", v == "alpha" ? "alpha" : "cp " * v, sg > 0 ? "+" : "-", step(v, f),
            from === nothing ? "" : " (from the converged next smaller step)"), enfd_line(fq))
        fq, fs
    end
    if ENFD_CONT                                                                           # enfdcont: continuation in the step, per variable and sign
        for v in vars, sg in (1, -1)
            prev = nothing
            for f in facs
                fq, fs = flow(v, f, sg, false; from=(prev !== nothing && prev.ok) ? prev : nothing)
                rec[(v, f, sg, false)] = fq; prev = fs
            end
        end
    else
        for v in vars, f in facs, sg in (1, -1); rec[(v, f, sg, false)] = flow(v, f, sg, false)[1]; end
    end
    if frozen_on
        for v in vars, sg in (1, -1); rec[(v, facs[1], sg, true)] = flow(v, facs[1], sg, true)[1]; end
    end
    en_set!(L.cond, tb); setq!(L, x)                                                       # the shared conditions back on the base's trips
    # 4. the table
    D(v, f, q; fz=false) = (p = rec[(v, f, 1, fz)]; m = rec[(v, f, -1, fz)]; val(r) = q == :L ? r.cl : q == :D ? r.cd : q == :tu ? r.t[1] : r.t[2]; (val(p) - val(m)) / (2step(v, f)))
    # the convergence error of a difference: twice the larger of the two flows' last-pass changes over twice the step
    E(v, f, q; fz=false) = (p = rec[(v, f, 1, fz)]; m = rec[(v, f, -1, fz)]; err(r) = q == :L ? abs(r.dcl) : q == :D ? abs(r.dcd) : abs(r.dt[q == :tu ? 1 : 2]); 2max(err(p), err(m)) / (2step(v, f)))
    hasa = "alpha" in vars
    function Dg(v, f; fz=false)                                                            # the drag at fixed lift, composed, and its error
        r_ = hasa ? D("alpha", f, :D; fz) / D("alpha", f, :L; fz) : rat
        eL = E(v, f, :L; fz); eD = E(v, f, :D; fz)
        er = hasa ? (E("alpha", f, :D; fz) + abs(r_) * E("alpha", f, :L; fz)) / abs(D("alpha", f, :L; fz)) : 0.0   # error of the ratio
        D(v, f, :D; fz) - r_ * D(v, f, :L; fz), eD + abs(r_) * eL + er * abs(D(v, f, :L; fz))
    end
    two = 1.0 in facs && 4.0 in facs
    # a variable's flags over its coupled stencil (every factor, both signs): converged, rules as the base's, trips active, any stagnated
    function flags(v)
        rs = [rec[(v, f, sg, false)] for f in facs for sg in (1, -1)]
        (conv=all(r -> r.ok, rs), same=all(r -> r.how == b.how, rs), act=all(enfd_active, rs) && enfd_active(b), stag=any(r -> r.stagnated, rs),
            sep=any(enfd_sepfp, rs))                                                       # (review W1.11e) a separation-branch fixed point
    end
    frozen_ok(v) = frozen_on && rec[(v, facs[1], 1, true)].ok && rec[(v, facs[1], -1, true)].ok
    out = Any[]
    for v in vars
        own = flags(v)
        qs = v == "alpha" ? [(:L, "dC_L/dalpha"), (:D, "dC_D/dalpha"), (:tu, "upper trip"), (:tl, "lower trip")] :
             [(:G, "drag at fixed lift"), (:L, "dC_L"), (:D, "dC_D (fixed incidence)"), (:tu, "upper trip"), (:tl, "lower trip")]
        for (q, nm) in qs
            # the drag at fixed lift is composed with the incidence flows: their flags enter its row (review M1), the frozen pair's too
            inh = q == :G && hasa; fa = inh ? flags("alpha") : own
            conv = own.conv && fa.conv; same = own.same && fa.same; act = own.act && fa.act; stg = own.stag || fa.stag
            fok = frozen_ok(v) && (!inh || frozen_ok("alpha"))
            vals = Dict(f => (q == :G ? Dg(v, f) : (D(v, f, q), E(v, f, q))) for f in facs)
            g_ = grad(v, q); Dh = vals[facs[1]][1]
            Ds = !two ? NaN : q != :G ? (16vals[1.0][1] - vals[4.0][1]) / 15 :                # g: composed from the extrapolated pieces
                (Dx(w, p) = (16D(w, 1.0, p) - D(w, 4.0, p)) / 15; Dx(v, :D) - (hasa ? Dx("alpha", :D) / Dx("alpha", :L) : rat) * Dx(v, :L))
            res = all(f -> vals[f][2] <= 1e-3 * abs(vals[f][1]), facs)
            fz = fok ? (q == :G ? Dg(v, facs[1]; fz=true)[1] : q in (:L, :D) ? D(v, facs[1], q; fz=true) : NaN) : NaN
            sh = (Dh - fz) / Dh
            ln = @sprintf("enfdcheck: %-10s %-24s D(h) %+.6e%s D* %s gradient %s ratio h %s 4h %s D* %s trunc(h) %s; error/|D| %s; frozen D(h) %s share %s; flows %s%s, rules %s, trips %s%s%s%s",
                v == "alpha" ? "alpha" : "cp " * v, nm, Dh, two ? @sprintf(" D(4h) %+.6e", vals[4.0][1]) : "", isnan(Ds) ? "-" : @sprintf("%+.6e", Ds),
                isnan(g_) ? "-" : @sprintf("%+.6e", g_), isnan(g_) ? "-" : @sprintf("%.5f", g_ / Dh), (two && !isnan(g_)) ? @sprintf("%.5f", g_ / vals[4.0][1]) : "-",
                (two && !isnan(g_)) ? @sprintf("%.5f", g_ / Ds) : "-", two ? @sprintf("%+.2e", (Dh - Ds) / Ds) : "-",
                join([@sprintf("%.1e", vals[f][2] / abs(vals[f][1])) for f in facs], " "), isnan(fz) ? "-" : @sprintf("%+.6e", fz), isnan(fz) ? "-" : @sprintf("%+.4f", sh),
                conv ? "converged" : "NOT ALL CONVERGED", stg ? " (one STAGNATED)" : "", same ? "unchanged" : "CHANGED", act ? "active" : "NOT ALL ACTIVE", res ? "" : ", UNRESOLVED",
                (q == :G && !hasa) ? " (incidence ratio from the gradient)" : "",
                string(inh ? " (flags include the incidence flows)" : "", (frozen_on && !fok && q in (:G, :L, :D)) ? " (a frozen flow not converged: no share)" : ""))
            sepr = own.sep || fa.sep                                                       # (review W1.11e) marked in the line and the row
            sepr && (ln *= " (SEPARATION-BRANCH FIXED POINT IN THE STENCIL: not for a gradient)")
            row = (; var=v, q, Dh, D4=two ? vals[4.0][1] : NaN, Ds, g=g_, frozen=fz, share=sh, conv, same, act, res, stag=stg, inherited=inh,
                frozen_ok=fok, errs=[vals[f][2] for f in facs])
            say(ln); push!(out, sepr ? merge(row, (sepfp=true,)) : row)
        end
    end
    serialize(joinpath(OUT, "enfdcheck.jls"), (; vars, facs, hs, ha, alpha, steps_key, frozen_on, en_h=EN_H,
        tol=(enfdtol=ENFD_TOL, enfdttol=ENFD_TTOL, enfdits=ENFD_ITS, stagnation=1e-10, guard=ENFD_GUARD, cont=ENFD_CONT), base=enfd_rec(b), stored_trips=t_st,
        start=(cl=cl0, cd=cd0, reading=(r0.upper, r0.lower), how=(r0.how_upper, r0.how_lower)),
        grad=(dLa=gr.dLa, dDa=gr.dDa, gL, gD, gG), K=C.K, flows=rec, table=out))
    say(@sprintf("enfdcheck: done in %.0f s; values in %s", time() - t00, joinpath(OUT, "enfdcheck.jls")))
end
if ENFD_ON
    en_fdcheck(L, x, alpha); say("END enfdcheck"); close(hio); close(logio); exit(0)
end

# replay=<tag> [every=k] (29 Nov 2026, opt-in; no effect without the key; for the videos: user, "for the final video use high mesh
# resolution"). No optimisation: the stored designs of the run <tag> (every k-th, and its last) are re-evaluated on THIS run's job
# and level, each at its own C_L: this level's mesh for its outline (mesh_for), direct Newton from the previous design's state, then
# the chord trim. Each is saved as iter_<its number>.jls with a history row (path "replay"). A design that fails is approached through
# the stored designs between it and the last that converged (each saved too); if there are none, it is skipped.
# rstart=coarse (29 Nov 2026): each design starts instead from ITS OWN stored state interpolated onto this level's mesh (the
# drivers' level-to-level prolongation, newton_prolong!), at its own incidence: at Mach 0.734 on 197k, direct Newton from the previous
# design's state (5.6e-3 chord away, the shock elsewhere) ended at 2.8e-3 of cold after 9 steps (29 min). The designs are then
# independent, and part=i/n takes only those with (number / every) mod n = i, for parallel processes.
if haskey(kv, "replay")
    rsrc = joinpath(get(ENV, "TRANSONIC_DESIGNS", joinpath(@__DIR__, "runs")), kv["replay"]); rev = Int(num("every", 1))
    RCOARSE = get(kv, "rstart", "previous") == "coarse"; RPART = haskey(kv, "part") ? parse.(Int, split(kv["part"], '/')) : [0, 1]
    inpart(k) = (k ÷ rev) % RPART[2] == RPART[1]
    "The source's own state interpolated onto this level's mesh `nd` for its outline (rstart=coarse)."
    function coarse_start(rr, nd)
        Lc = lin_on_nodes(L, rr.nodes); setq!(Lc, rr.x); residual(Lc, rr.x)           # the source's fields, ghost cells and eddy viscosity
        Lf = lin_on_nodes(L, nd); f = Lf.s.NI ÷ Lc.s.NI
        M.newton_prolong!(Lf.s, Lc.s, f); Lf.s.gam = Lc.s.gam
        getq(Lf)
    end
    rall = sort([parse(Int, m_.captures[1]) for m_ in filter(!isnothing, match.(r"^iter_(\d+)\.jls$", readdir(rsrc)))])
    rq = filter(inpart, rev > 1 ? unique([rall[1:rev:end]; rall[end]]) : copy(rall)); rdone = it0; rexp = Set{Int}()
    say(@sprintf("replay start: %s; part %d of %d", RCOARSE ? "each design from its own state interpolated to this level" : "each design from the previous one's state", RPART[1], RPART[2]))
    say(@sprintf("replay of %s on level 1/%d: %d of its %d stored designs (every %d), from iteration %d", kv["replay"], level, length(rq), length(rall), rev, it0))
    # follow=true: the source may still be running; its new designs are taken as they are stored (every k-th by number, and its last
    # once its log has its END line), the replay waiting up to 3 h for each
    RFOLLOW = get(kv, "follow", "false") == "true"; rwait = time()
    while true
    global rall, rdone, rwait
    while !isempty(rq)
        global L, x, alpha, cl, cd, px, py, cm, CLT, rdone
        rit = popfirst!(rq); rit <= rdone && continue
        tr0 = time(); rr_ = deserialize(joinpath(rsrc, @sprintf("iter_%02d.jls", rit))); CLT = rr_.cl
        res_ = try
            nd_ = mesh_for(rr_.px, rr_.py)
            RCOARSE ? trimmed_flow(L, nd_, coarse_start(rr_, nd_), rr_.alpha) : trimmed_flow(L, nd_, x, alpha)
        catch err
            say(@sprintf("   replay of iteration %d failed (%.0f s): %s", rit, time() - tr0, sprint(showerror, err)[1:min(end, 160)])); nothing
        end
        if res_ === nothing
            mids = RCOARSE ? Int[] : [k for k in rall if rdone < k < rit]
            if !isempty(mids) && !(rit in rexp)
                push!(rexp, rit); prepend!(rq, [mids; rit]); say("   approached through the stored designs ", join(mids, ", "))
            else
                say("   iteration ", rit, " skipped")
            end
            set_alpha!(L, x, alpha); continue
        end
        L, x, alpha, cl, cd = res_[1], res_[2], res_[1].alpha, res_[3], res_[4]; px, py = outline_of(L.nodes)
        cm = CM_ON ? cm_total(L, x) : NaN; CM_ON && setq!(L, x)
        thq_ = max_thickness(px, py); rmq_ = range_min(px, py)
        println(hio, join((rit, cd, cl, alpha, thq_.t, thq_.x, 0.0, 0.0, 0.0, 0, "replay", round(time() - tr0; digits=1), rmq_[1], min_thickness(px, py)..., rmq_[2], cm, clm.value, area_of(px, py), nose_radius(px, py)), ",")); flush(hio)
        save_iter(rit, L, x, alpha, cl, cd, hasproperty(rr_, :a) ? rr_.a : a); rdone = rit
        say(@sprintf("replay of iteration %2d: C_D %.8f (source %.8f)  C_L %.9f  alpha %.5f deg (source %.5f)  maximum thickness %.6f  C_m %.6f  residual %.1e  (%.0f s)",
            rit, cd, rr_.cd, cl, alpha, rr_.alpha, thq_.t, cm, worst(L, x), time() - tr0))
    end
    RFOLLOW || break
    srcended = isfile(joinpath(rsrc, "log.txt")) && occursin(r"(^|\n)END ", read(joinpath(rsrc, "log.txt"), String))
    rall = sort([parse(Int, m_.captures[1]) for m_ in filter(!isnothing, match.(r"^iter_(\d+)\.jls$", readdir(rsrc)))])
    newits = [k for k in rall if k > rdone && k % rev == 0 && inpart(k)]
    (srcended && !isempty(rall) && rall[end] > rdone && inpart(rall[end])) && push!(newits, rall[end])
    if isempty(newits)
        (srcended || time() - rwait > 3 * 3600) && break
        sleep(60); continue
    end
    append!(rq, unique(newits)); rwait = time()
    end
    say("END replay of ", kv["replay"]); close(hio); close(logio); exit(0)
end

for it in it0+1:iters
    global px, py, x, alpha, cl, cd, L, a, cm, clm, cgstate, afail, failage, alast, CLT, DLA_LAST, CLGATEREF
    t1 = time()
    (CLRAMP > 0 && CLT < CLFINAL - 1e-12 && !gate_open()) && say(@sprintf("   lift target held at %.6f (clgate: dC_L/dalpha %.5f per deg, below %.2f x %.5f)", CLT, DLA_LAST, CLGATE, CLGATEREF))
    if CLRAMP > 0 && CLT < CLFINAL - 1e-12 && gate_open()
        # clramp: the lift target raised and the current design trimmed to it before the gradient (see the key's note)
        clold = CLT; CLT = min(CLFINAL, CLT + CLRAMP); trq = time()
        try
            Lr, xr, clr, cdr = trimmed_flow(L, L.nodes, x, alpha; conv=false)
            abs(clr - CLT) < max(TRIMTOL, 1e-6) || error(@sprintf("trim ended at C_L %.9f", clr))
            L, x, alpha, cl, cd = Lr, xr, Lr.alpha, clr, cdr
            CM_ON && (cm = cm_total(L, x); setq!(L, x))
            METHOD == "sqp" && (SQP.last[] = nothing)                                       # no quasi-Newton pair across the raise
            say(@sprintf("   lift target raised %.6f -> %.6f (clramp): C_L %.9f at %.5f deg, C_D %.8f, C_m %.6f, residual %.1e (%.0f s)", clold, CLT, cl, alpha, cd, cm, worst(L, x), time() - trq))
        catch err
            CLT = clold; set_alpha!(L, x, alpha)
            say(@sprintf("   lift target NOT raised from %.6f (clramp: %s; %.0f s)", clold, sprint(showerror, err)[1:min(end, 160)], time() - trq))
        end
    end
    EN_ON && en_set!(L.cond, EN_CUR[])                        # trans=en: the accepted design's trips
    gr = gradients(L, x; moment=CM_ON, xy=PARAM_SPLINE)
    DLA_LAST = gr.dLa; (CLGATE > 0 && !isfinite(CLGATEREF)) && (CLGATEREF = gr.dLa; say(@sprintf("   clgate: reference dC_L/dalpha %.5f per deg (this gradient's); the target rises while the slope is at least %.5f", CLGATEREF, CLGATE * CLGATEREF)))
    g = gr.sD .- (gr.dDa / gr.dLa) .* gr.sL                                                # drag at fixed lift: the incidence restores the lift
    if PARAM_SPLINE                                                                         # param=spline: the same in the design variables, and the metric there
        ga = alpha_grad_xy(SPL[], gr.gxD .- (gr.dDa / gr.dLa) .* gr.gxL, gr.gyD .- (gr.dDa / gr.dLa) .* gr.gyL); SPF = spline_metric(SPL[], gr)
    end
    if MP_ON                                                                                # (2 Dec 2026; 10 Dec: any number of points) multipoint: each point's fixed-lift gradient, weighted
        PARAM_SPLINE ? (ga = (1 - MP_WSUM) .* ga) : (g = (1 - MP_WSUM) .* g)
        for (k, p) in enumerate(MPTS)
            tg = time(); m2 = MP[][k]; gr2 = gradients(m2.L, m2.x; moment=false, xy=PARAM_SPLINE)
            if PARAM_SPLINE
                ga2 = alpha_grad_xy(SPL[], gr2.gxD .- (gr2.dDa / gr2.dLa) .* gr2.gxL, gr2.gyD .- (gr2.dDa / gr2.dLa) .* gr2.gyL)
                ga = ga .+ p.w .* ga2
            else                                                                            # (10 Dec 2026) the node gradient at fixed lift, on the same mesh as the design point's
                g = g .+ p.w .* (gr2.sD .- (gr2.dDa / gr2.dLa) .* gr2.sL)
            end
            MP[][k] = merge(m2, (gr=gr2,))
            say(@sprintf("   multipoint, %s: C_D %.8f at %.5f deg (dC_L/dalpha %.5f there); weight %.2f (%.0f s)", ptname(k), m2.cd, m2.alpha, gr2.dLa, p.w, time() - tg))
        end
        say(@sprintf("   multipoint: objective %.8f (design point weight %.2f)", mpobj(cd, [m.cd for m in MP[]]), 1 - MP_WSUM))
    end
    METHOD == "sqp" && (PARAM_SPLINE ? sqp_record_spline!(SPL[], ga, SPF) : sqp_record!(px, py, gr, g))   # the pair of the last step joins the quasi-Newton memory
        local move, slope, cgnew, clslope, cgused
    cgnew = nothing; clslope = 0.0; cgused = false
    if MODE == "camber"
        # the whole thickness distribution is kept: the step is a vertical displacement c(x) of BOTH surfaces at the same x (a
        # change of the mean line), c a chordwise low-pass limited function, free at the leading edge and zero at the trailing edge
        cdir, slope = camber_direction(g, gr)
        say(@sprintf("   gradient: dC_L/dalpha %.5f, dC_D/dalpha %.6f per deg; predicted dC_D per unit largest vertical displacement of the mean line %.4e; largest at x/c %.3f, at the leading edge %.2f of it; (%.0f s)",
            gr.dLa, gr.dDa, slope, CGRID[argmax(abs.(cdir))], abs(cdir[1]), time() - t1))
        move = aa -> (zeros(length(gr.x)), aa .* camber_at(cdir, gr.x), 1.0, max_thickness(px, py).t, range_min(px, py)[1], 0)
    else
        # the smooth descent direction with the leading edge's chordwise position held and every active lower bound held to first
# order (opt_constraints.jl: free_direction); bounds on functionals of the flow: the pitching moment (its gradient at fixed
# lift from a third adjoint) and the low-speed maximum lift (JXfoil; its gradient only when the design is near the bound)
if PARAM_SPLINE
    # param=spline (opt_spline.jl): the same direction in the design variables of the curve; the trial moves the control points
    funcs = Any[]
    CM_ON && push!(funcs, (name="pitching moment", value=cm, b=CMMIN, margin=CMACT,
                           ga=alpha_grad_xy(SPL[], gr.gxM .- (gr.dMa / gr.dLa) .* gr.gxL, gr.gyM .- (gr.dMa / gr.dLa) .* gr.gyL)))
    if CLMAX_ON                                                                             # (1 Dec 2026) the low-speed maximum lift, as in the default mode
        pre = CLMAX_BATCH && clm.value <= CLMAX_MIN + CLMAX_ACT                            # clmaxbase=batch: the batch below reads the value
        if !pre && (clm.age >= CLMAX_EVERY || clm.value <= CLMAX_MIN + CLMAX_NEAR)       # refresh the value (one polar)
            sw = stall_sweep(clm.astall); rq = jx_clmax([(px, py)]; a0=sw.a0, a1=sw.a1)[1]
            isfinite(rq[1]) && (clm = (value=rq[1], astall=rq[2], age=0))
        end
        if pre || clm.value <= CLMAX_MIN + CLMAX_ACT                                        # near the bound: its derivatives in the design variables
            tj = time(); gdual = nothing
            if CLMAX_GRAD_DUAL                                                              # (2 Dec 2026) one request: the reading and its dual gradient
                qx_, qy_, dX_, dY_ = spline_directions(SPL[]); sw = stall_sweep(clm.astall)
                rd_ = jx_dual_request(qx_, qy_, dX_, dY_, string("clmax2 ", STALL_RE, " ", STALL_NCRIT, " ", sw.a0, " ", sw.a1, " 1.0 ", CLMAX_RTOL, " ", CLMAX_FIT, " grad"))
                isfinite(rd_.value) && (clm = (value=rd_.value, astall=rd_.alpha, age=0))
                say(@sprintf("   low-speed C_L max %.4f at %.2f deg (robust, %s): dual derivatives %s (%.0f s)", rd_.value, rd_.alpha, rd_.status,
                    rd_.gstat, time() - tj))
                rd_.gstat == "dual" && (gdual = rd_.grad)
            end
            if gdual !== nothing
                gcla = gdual; rcla = Tuple{Float64,Float64,String}[]; b0 = (clm.value, clm.astall, "dual request")
            else
                gcla, rcla, b0 = spline_clmax_gradient(SPL[], clm.value, clm.astall; batch=CLMAX_BATCH)
                CLMAX_BATCH && isfinite(b0[1]) && (clm = (value=b0[1], astall=b0[2], age=0))
            end
            say(@sprintf("   low-speed C_L max %.4f at %.2f deg (%sbound %.4f): derivatives over the %d design variables from %s, %d failed (%.0f s): %s",
                clm.value, clm.astall, CLMAX_BATCH ? "read in the batch, " * b0[3] * "; " : "", CLMAX_MIN, length(gcla), gdual !== nothing ? "one dual request" : "as many polars", count(r -> !isfinite(r[1]), rcla), time() - tj, join([@sprintf("%+.2f", v) for v in gcla], " ")))
            push!(funcs, (name="low-speed maximum lift", value=clm.value, b=CLMAX_MIN, margin=CLMAX_ACT, ga=gcla))
        end
    end
    if PDR_ON || SHARP_ON                                                                   # (2 Dec 2026) leading-edge stall
        outs_ = spline_perturbed(SPL[], PDR_H); DYNOW[] = le_sharpness(outs_[1]...)
        if SHARP_ON && DYNOW[] <= DY_MIN + DY_ACT
            gdy = [(le_sharpness(o...) - DYNOW[]) / PDR_H for o in outs_[2:end]]
            push!(funcs, (name="leading-edge sharpness", value=DYNOW[], b=DY_MIN, margin=DY_ACT, ga=gdy))
        end
        if PDR_ON
            tj = time(); rp_ = jx_pdr([outs_[1]])[1]; isfinite(rp_[1]) && (PDNOW[] = rp_[1]); gpd = Float64[]
            if PDNOW[] <= PDR_MIN + PDR_ACT && PDR_GRAD_DUAL                                 # (2 Dec 2026) one inviscid dual solve
                qx_, qy_, dX_, dY_ = spline_directions(SPL[])
                rd_ = jx_dual_request(qx_, qy_, dX_, dY_, string("pdrd ", PDR_DCP, " ", PDR_A0, " ", PDR_A1, " ", PDR_DA))
                rd_.gstat == "dual" && (gpd = rd_.grad)
            end
            if PDNOW[] <= PDR_MIN + PDR_ACT && isempty(gpd)
                rps = jx_pdr(outs_[2:end]); gpd = [isfinite(r[1]) ? (r[1] - PDNOW[]) / PDR_H : 0.0 for r in rps]
            end
            if PDNOW[] <= PDR_MIN + PDR_ACT
                push!(funcs, (name="leading-edge stall (pressure difference rule)", value=PDNOW[], b=PDR_MIN, margin=PDR_ACT, ga=gpd))
            end
        end
        say(@sprintf("   leading edge: pressure-difference-rule C_L %s (bound %s)%s; sharpness dy %.4f %% chord (bound %s)%s",
            PDR_ON ? @sprintf("%.4f at %.3f deg", PDNOW[], rp_[2]) : "-", PDR_ON ? @sprintf("%.4f", PDR_MIN) : "-",
            PDR_ON && !isempty(gpd) ? @sprintf(": derivatives over the %d design variables (%.0f s): %s", length(gpd), time() - tj, join([@sprintf("%+.2f", v) for v in gpd], " ")) : "",
            100DYNOW[], SHARP_ON ? @sprintf("%.4f %%", 100DY_MIN) : "none", SHARP_ON && DYNOW[] <= DY_MIN + DY_ACT ? " (in the direction)" : ""))
    end
    if SEP_ON                                                                               # (2 Dec 2026) the off-design separation sensor and its gradient
        tj = time(); qx_, qy_, dX_, dY_ = spline_directions(SPL[])
        rs_ = jx_dual_request(qx_, qy_, dX_, dY_, string("sepd ", SEP_RE, " ", SEP_NCRIT, " ", SEP_CL, " ", SEP_EPS, " grad"))
        isfinite(rs_.value) && (SEPNOW[] = rs_.value); gsep = rs_.gstat == "dual" ? rs_.grad : Float64[]
        if SEPNOW[] >= SEP_MAX - SEP_ACT && isempty(gsep)                                    # refused: one-sided differences
            outs_s = spline_perturbed(SPL[], SEP_H); rss = jx_sep(outs_s[2:end])
            gsep = [isfinite(r[1]) ? (r[1] - SEPNOW[]) / SEP_H : 0.0 for r in rss]
        end
        SEPNOW[] >= SEP_MAX - SEP_ACT && push!(funcs, (name="off-design separation", value=-SEPNOW[], b=-SEP_MAX, margin=SEP_ACT, ga=-gsep))
        say(@sprintf("   off-design separation: sensor %.5f at %.3f deg (C_L %.3f; bound %.4f, %s; gradient %s, %.0f s)%s", SEPNOW[], rs_.alpha, SEP_CL, SEP_MAX,
            rs_.status, rs_.gstat, time() - tj, isempty(gsep) ? "" : ": " * join([@sprintf("%+.4f", v) for v in gsep], " ")))
    end
    if CTRL_ON                                                                              # (2 Dec 2026) control power: the readings and their gradients
        tj = time(); qx_, qy_, dX_, dY_ = ctrl_directions(SPL[])
        ids = [jx_submit(qx_, qy_, ctrl_par(c; grad=true); dX=dX_, dY=dY_) for c in CTRL]
        for (k, c) in enumerate(CTRL)
            rc = ctrl_parse(jx_collect(ids[k])); g_ = rc.grad
            c.now[] = rc.value                       # (Amendment 3) NaN when the lift does not reach the target: not held, the rule governs
            if c.now[] >= c.lmax - CTRL_ACT && isempty(g_)                                   # refused: one-sided differences
                outs_c = ctrl_perturbed(SPL[], CTRL_H); idc = [jx_submit(o..., ctrl_par(c)) for o in outs_c[2:end]]
                g_ = [(v = ctrl_parse(jx_collect(i)).value; isfinite(v) ? (v - c.now[]) / CTRL_H : 0.0) for i in idc]
            end
            c.now[] >= c.lmax - CTRL_ACT && push!(funcs, (name=c.name, value=-c.now[], b=-c.lmax, margin=CTRL_ACT, ga=-g_))
            say(@sprintf("   %s: separation %s %.5f at C_L %+.4f, %+.3f deg (limit %.5f; %s; gradient %s)%s", c.name, CTRL_KIND, c.now[], c.cl, rc.alpha, c.lmax,
                rc.status, rc.gstat, isempty(g_) ? "" : ": " * join([@sprintf("%+.4f", v) for v in g_], " ")))
        end
        if CTRL_PDR > 0                                                                     # (2 Dec 2026, Amendment 3) the rule and its gradient
            idp = [jx_submit(qx_, qy_, ctrl_ppar(c; grad=true); dX=dX_, dY=dY_) for c in CTRL]
            for (k, c) in enumerate(CTRL)
                rp_ = ctrl_parse(jx_collect(idp[k])); c.pnow[] = rp_.value; gp_ = rp_.grad
                if isfinite(c.pnow[]) && c.pnow[] <= c.pmin[] + CTRL_PDRACT && isempty(gp_)       # refused: one-sided differences
                    outs_p = ctrl_perturbed(SPL[], CTRL_H); idq_ = [jx_submit(o..., ctrl_ppar(c)) for o in outs_p[2:end]]
                    gp_ = [(v = ctrl_parse(jx_collect(i)).value; isfinite(v) ? (v - c.pnow[]) / CTRL_H : 0.0) for i in idq_]
                end
                isfinite(c.pnow[]) && c.pnow[] <= c.pmin[] + CTRL_PDRACT && push!(funcs, (name=c.pname, value=c.pnow[], b=c.pmin[], margin=CTRL_PDRACT, ga=gp_))
                say(@sprintf("   %s: rule lift %.5f at %+.3f deg (bound %.5f; %s; gradient %s)%s", c.pname, c.pnow[], rp_.alpha, c.pmin[], rp_.status, rp_.gstat,
                    isempty(gp_) ? "" : ": " * join([@sprintf("%+.4f", v) for v in gp_], " ")))
            end
        end
        say(@sprintf("   control power: %d readings (%.0f s)", length(CTRL) * (CTRL_PDR > 0 ? 2 : 1), time() - tj))
    end
    fd = spline_direction(SPL[], px, py, gr, ga, a, funcs, SPF); names = fd.names; cons = fd.cons
    dnod = alpha_disp(SPL[], fd.d); dscale = maximum(dnod); d = fd.d ./ dscale; slope = dot(ga, d)   # predicted change of C_D per unit largest node displacement
    kcl_ = findfirst(fc -> fc.name == "low-speed maximum lift", funcs); clslope = kcl_ === nothing ? 0.0 : dot(funcs[kcl_].ga, d)
    kse_ = findfirst(fc -> fc.name == "off-design separation", funcs); SEP_SLOPE[] = kse_ === nothing ? 0.0 : -dot(funcs[kse_].ga, d)   # (2 Dec 2026)
    for c in CTRL; kc_ = findfirst(fc -> fc.name == c.name, funcs); c.slope[] = kc_ === nothing ? 0.0 : -dot(funcs[kc_].ga, d); end
    for c in CTRL; kp_ = findfirst(fc -> fc.name == c.pname, funcs); c.pslope[] = kp_ === nothing ? 0.0 : dot(funcs[kp_].ga, d); end
    kpd_ = findfirst(fc -> fc.name == "leading-edge stall (pressure difference rule)", funcs); PD_SLOPE[] = kpd_ === nothing ? 0.0 : dot(funcs[kpd_].ga, d)
    kdy_ = findfirst(fc -> fc.name == "leading-edge sharpness", funcs); DY_SLOPE[] = kdy_ === nothing ? 0.0 : dot(funcs[kdy_].ga, d)
    (METHOD == "sqp" && sqp_ready()) && say(@sprintf("   quadratic programme: natural step %.2e chord (largest displacement), trust radius %.2e, %d pairs in memory", dscale, a, length(SQP.S)))
    rmn = range_min(px, py); kdm = argmax(dnod)
    say(@sprintf("   gradient: dC_L/dalpha %.5f, dC_D/dalpha %.6f per deg; predicted dC_D per unit largest displacement %.4e; held to first order: %s; maximum thickness %.5f (bound %.5f), smallest thickness over x/c %.2f to %.2f %.5f at %.3f (bound %.5f); largest displacement at x/c %.3f (%s); (%.0f s)",
        gr.dLa, gr.dDa, slope, join(names, ", "), fd.thm.t, TMIN, XA, XB, rmn[1], rmn[2], ENVT > 0 ? NaN : TLOC, px[kdm], py[kdm] > 0 ? "upper" : "lower", time() - t1))
    ENVT > 0 && say(@sprintf("   envelope: smallest margin %.6f at x/c %.3f; area %.6f (bound %.6f)", envelope_min(px, py)..., area_of(px, py), AMIN))
    say("   ", spline_state_line(SPL[]))
    offs = fd.offset; offmax = maximum(alpha_disp(SPL[], offs); init=0.0)
    offmax > 0 && say(@sprintf("   a violated bound on the flow is restored by an added displacement of at most %.2e chord", offmax))
    if RESTJOINT                                                                            # restjoint (6 Dec 2026): the return's first-order changes
        empty!(POFF)
        for c in CTRL
            kc_ = findfirst(fc -> fc.name == c.name, funcs); kc_ === nothing || (POFF[c.name] = -dot(funcs[kc_].ga, offs))
            kp_ = findfirst(fc -> fc.name == c.pname, funcs); kp_ === nothing || (POFF[c.pname] = dot(funcs[kp_].ga, offs))
        end
        offmax > 0 && say("   joint return (restjoint), first-order changes of the bounds: ", join([@sprintf("%s %+.5f", k, v) for (k, v) in sort(collect(POFF))], "; "))
    end
    move = aa -> begin
        Pq, qx_, qy_, sc_, nret_ = spline_retract(SPL[], aa .* d .+ (offmax > aa ? (aa / offmax) .* offs : offs), gr, cons, SPF, px, py)
        SP_TRIAL[] = Pq
        rmq_ = ENVT > 0 ? envelope_min(qx_, qy_) : range_min(qx_, qy_)
        (qx_[2:end-1] .- px[2:end-1], qy_[2:end-1] .- py[2:end-1], sc_, max_thickness(qx_, qy_).t, rmq_[1], nret_)
    end
    bfc = nothing
else
@label rebuild_direction
funcs = Any[]
CM_ON && push!(funcs, (name="pitching moment", value=cm, b=CMMIN, g=gr.sM .- (gr.dMa / gr.dLa) .* gr.sL, margin=CMACT))
bfc = BUFFET_ON ? buffet_func!(L, x, alpha, gr, g) : nothing                        # the buffet bound, while the design is near it
bfc === nothing || push!(funcs, bfc)
if CLMAX_ON
    if clm.age >= CLMAX_EVERY || clm.value <= CLMAX_MIN + CLMAX_NEAR                # refresh the value (one polar)
        sw = stall_sweep(clm.astall); rq = jx_clmax([(px, py)]; a0=sw.a0, a1=sw.a1)[1]
        isfinite(rq[1]) && (clm = (value=rq[1], astall=rq[2], age=0))
    end
    if clm.value <= CLMAX_MIN + CLMAX_ACT
        tj = time(); gcl, Dcl, xcl = clmax_gradient(px, py, gr, clm.value, clm.astall)
        say(@sprintf("   low-speed C_L max %.4f at %.2f deg (bound %.4f): gradient from %d polars (%.0f s); change per chord of a unit push at x/c (negative: lower surface) %s", clm.value, clm.astall, CLMAX_MIN, length(Dcl), time() - tj,
            join([@sprintf("%+.3f: %+.2f", xcl[k], Dcl[k]) for k in eachindex(Dcl)], ", ")))
        push!(funcs, (name="low-speed maximum lift", value=clm.value, b=CLMAX_MIN, g=gcl, margin=CLMAX_ACT))
    end
end
fd = free_direction(px, py, gr, g, a, funcs, cgstate); cgnew = fd.cg; names = fd.names; cons = fd.cons; cgused = fd.cgbeta > 0
dscale = maximum(abs, fd.d); d = fd.d ./ dscale; slope = sum(gr.ds .* g .* d)        # predicted change of C_D per unit largest displacement
(METHOD == "sqp" && sqp_ready()) && say(@sprintf("   quadratic programme: natural step %.2e chord (largest displacement), trust radius %.2e, %d pairs in memory", dscale, a, length(SQP.S)))
clslope = any(fc -> fc.name == "low-speed maximum lift", funcs) ? sum(gr.ds .* funcs[end].g .* d) : 0.0
rmn = range_min(px, py)
say(@sprintf("   gradient: dC_L/dalpha %.5f, dC_D/dalpha %.6f per deg; predicted dC_D per unit largest displacement %.4e; held to first order: %s; maximum thickness %.5f (bound %.5f), smallest thickness over x/c %.2f to %.2f %.5f at %.3f (bound %.5f); largest displacement at x/c %.3f (%s)%s; (%.0f s)",
    gr.dLa, gr.dDa, slope, join(names, ", "), fd.thm.t, TMIN, XA, XB, rmn[1], rmn[2], ENVT > 0 ? NaN : TLOC, gr.x[argmax(abs.(d))], gr.y[argmax(abs.(d))] > 0 ? "upper" : "lower",
    fd.cgbeta > 0 ? @sprintf("; conjugate factor %.2f", fd.cgbeta) : "", time() - t1))
ENVT > 0 && say(@sprintf("   envelope: smallest margin %.6f at x/c %.3f; area %.6f (bound %.6f)", envelope_min(px, py)..., area_of(px, py), AMIN))
maximum(abs, fd.offset) > 0 && say(@sprintf("   a violated bound on the flow is restored by an added displacement of at most %.2e chord", maximum(abs, fd.offset)))
offs = fd.offset
# the restoring displacement of a violated flow bound is never larger than the trial step itself (23 Nov 2026: unscaled, it made
# every trial of opt_l_oat_hold fail whatever the step, 3e-4 chord where the chord iteration carried 1e-4)
offmax = maximum(abs, offs)
move = aa -> ((qx, qy, sc, tq, t9q, x9q, nret) = retract_bounds(px, py, aa .* d .+ (offmax > aa ? (aa / offmax) .* offs : offs), gr, cons); (qx[2:end-1] .- px[2:end-1], qy[2:end-1] .- py[2:end-1], sc, tq, t9q, nret))
bfc === nothing || buffet_note!(bfc, gr, d, offs)
(bfc !== nothing && buffet_probe!(L, gr, move, buffet_step(a))) && @goto rebuild_direction   # key buffet_probe: the gradient was corrected along this step
end                                                                                     # (param=spline: end of the alternative)
    end
    slope < 0 || (say("   the direction is not a descent direction; stopping"); break)
    # method=sqp: the first trial is the programme's own solution when it lies inside the trust radius a, else the solution shortened to it
    BUFFET_ON && (a = buffet_step(a))                         # while the buffet bound is violated the trial is not shorter than buffet_rstep
    acap = a; anat = (METHOD == "sqp" && sqp_ready()) ? dscale : Inf; a = min(a, anat)
    accepted = false; trials = 0; local best; clmq = (value=clm.value, astall=clm.astall, age=clm.age + 1)
    restacc = false; rgain = NaN                                # cmrestore: the step was accepted for the moment alone, and C_m's rise over its share
    while a >= amin && trials < 7
        trials += 1; t2 = time()
        EN_ON && en_set!(L.cond, EN_CUR[])                    # trans=en: each trial starts from the accepted design's trips
        vx, vy, sc, tq, t9q, nret = move(a)
        if PARAM_SPLINE && !SP_RETRACT_OK[]                                                # param=spline: the restoring passes did not end inside the bounds
            say(@sprintf("      trial %d: largest displacement %.2e chord: the bounds were not restored in %d passes; shorter step", trials, a, nret)); a *= 0.4; continue
        end
        ndq = deform(L.nodes, vx, vy)
        tsm = min_thickness(outline_of(ndq)...)
        if tsm[1] <= 0                                                                     # the two surfaces would cross: not an outline
            say(@sprintf("      trial %d: largest displacement %.2e chord: the surfaces cross at x/c %.3f; shorter step", trials, a, tsm[2])); a *= 0.4; continue
        end
        fq = folded_cells(ndq)                                                             # (30 Nov 2026) a folded cell is not a mesh: shorter step
        if fq.n > 0
            say(@sprintf("      trial %d: largest displacement %.2e chord: the mesh would fold %d cells (the smallest near x %.4f, y %.4f); shorter step", trials, a, fq.n, fq.at...)); a *= 0.4; continue
        end
        tr = Float64[]; path = "chord"; res = bordered_solve(L, ndq, x, alpha, gr.Fl, gr.Ga, gr.gl, gr.cla; trace=tr)
        res === nothing && say("         (flow residuals of the chord iteration, first to last: ", join([@sprintf("%.0e", w) for w in tr[unique(vcat(1:min(3, length(tr)), max(1, length(tr) - 3):length(tr)))]], " "), "; ", length(tr), " iterations)")
        if res === nothing && a <= REFRESH
            # the factorisation of the last accepted design does not carry even this small step: a Jacobian is taken on the
            # trial mesh at the old state, and the chord iteration repeated with it (one more factorisation)
            res = try
                L2 = lin_on_nodes(L, ndq); set_alpha!(L2, x, alpha); J2, _ = jacobian(L2, x; verbose=false); F2 = direct_lu(J2)
                Ga2, cla2, _ = alpha_partials(L2, x); gl2, _ = load_gradient(L2, x); tr = Float64[]
                bordered_solve(L, ndq, x, alpha, F2, Ga2, gl2, cla2; trace=tr)
            catch err
                say("         (fresh Jacobian: ", sprint(showerror, err)[1:min(end, 120)], ")"); nothing
            end
            path = "chord with a fresh Jacobian"
            res === nothing && say("         (with a fresh Jacobian: ", join([@sprintf("%.0e", w) for w in tr[unique(vcat(1:min(3, length(tr)), max(1, length(tr) - 3):length(tr)))]], " "), ")")
        end
        res === nothing && say(@sprintf("      trial %d: largest displacement %.2e chord: the chord iteration did not converge (%.0f s)%s", trials, a, time() - t2, FALLBACK ? "; direct Newton" : "; shorter step"))
        if res === nothing && FALLBACK
            path = "Newton"
            res = try
                Lq, xq, clq, cdq = trimmed_flow(L, ndq, x, alpha); (Lq, xq, clq, cdq, 0)
            catch err
                say("      trial failed: ", sprint(showerror, err)[1:min(end, 160)]); nothing
            end
        end
        if res === nothing; afail = a; failage = 0; a *= 0.4; continue; end
        Lq, xq, clq, cdq, nit = res; wq = worst(Lq, xq)
        if EN_ON                                                                           # (4 Dec 2026) trans=en: the trial's trips and flow to their fixed point
            fq_ = en_fixed_point(Lq, xq, (Lc, xc) -> begin
                    r_ = bordered_solve(L, ndq, xc, Lc.alpha, gr.Fl, gr.Ga, gr.gl, gr.cla)
                    (r_ === nothing && FALLBACK) && (r_ = try; t_ = trimmed_flow(L, ndq, xc, Lc.alpha); (t_..., 0); catch; nothing; end)
                    r_ === nothing ? nothing : (r_[1], r_[2], r_[3], r_[4])
                end; label="   ")
            if fq_ === nothing
                en_set!(L.cond, EN_CUR[]); say(@sprintf("      trial %d: largest displacement %.2e chord: no fixed point of flow and trips; shorter step", trials, a)); afail = a; failage = 0; a *= 0.4; continue
            end
            Lq, xq, clq, cdq = fq_[1], fq_[2], fq_[3], fq_[4]; wq = worst(Lq, xq)
        end
        say(@sprintf("      trial %d: largest displacement %.2e chord; chord scale %.8f, maximum thickness %.8f, %s %.8f (%d passes); C_D %.8f (change %+.3e, predicted %+.3e, ratio %.3f), C_L %.9f, alpha %.5f; %s %d, residual %.1e (%.0f s)",
            trials, a, sc, tq, RANGE_LABEL, t9q, nret, cdq, cdq - cd, a * slope, (cdq - cd) / (a * slope), clq, Lq.alpha, path, nit, wq, time() - t2))
        (KINK > 0 && UNKINK_LAST.moves > 0) && say(@sprintf("         (kink: %d node moves near the nose, the largest %.2e chord)", UNKINK_LAST.moves, UNKINK_LAST.dmax))
        JQ[] = cdq; JC[] = cd                                                              # the objective of the trial and of the design
        if MP_ON                                                                           # (2 Dec 2026; 10 Dec: any number of points) multipoint: the trial at the other points
            qs = Any[]; mpfail = false
            for (k, p) in enumerate(MPTS)
                m2 = MP[][k]; t3 = time(); tr2 = Float64[]; clk = ptcl(p)
                r2 = bordered_solve(m2.L, ndq, m2.x, m2.alpha, m2.gr.Fl, m2.gr.Ga, m2.gr.gl, m2.gr.cla; trace=tr2, clt=clk)
                if r2 === nothing && FALLBACK
                    r2 = try
                        tf = trimmed_flow(m2.L, ndq, m2.x, m2.alpha; target=clk); (tf..., 0)
                    catch err
                        say("         ", ptname(k), ": ", sprint(showerror, err)[1:min(end, 160)]); nothing
                    end
                end
                if r2 === nothing
                    say(@sprintf("         %s: no converged flow (%.0f s); shorter step", ptname(k), time() - t3)); mpfail = true; break
                end
                Lq2, xq2, clq2, cdq2, _ = r2; wq2 = worst(Lq2, xq2); push!(qs, (L=Lq2, x=xq2, alpha=Lq2.alpha, cl=clq2, cd=cdq2, gr=nothing))
                say(@sprintf("         %s: C_D %.8f (change %+.3e), C_L %.9f at %.5f deg, residual %.1e (%.0f s)", ptname(k), cdq2, cdq2 - m2.cd, clq2, Lq2.alpha, wq2, time() - t3))
                wq = max(wq, wq2); abs(clq2 - clk) < max(1e-7, CLTOL) || (wq = Inf)
            end
            if mpfail; afail = a; failage = 0; a *= 0.4; continue; end
            MPQ[] = qs; JQ[] = mpobj(cdq, [q.cd for q in qs]); JC[] = mpobj(cd, [m.cd for m in MP[]])
            say(@sprintf("         objective %.8f (change %+.3e, predicted %+.3e, ratio %.3f)", JQ[], JQ[] - JC[], a * slope, (JQ[] - JC[]) / (a * slope)))
        end
        okf = true; cmq = NaN
if CM_ON
    cmq = cm_total(Lq, xq); setq!(Lq, xq)
    cmq >= min(CMMIN, cm) - CMTOL || (okf = false; say(@sprintf("         C_m %.6f is below its bound %.6f; shorter step", cmq, CMMIN)))
end
if okf && CLMAX_ON && JQ[] < JC[] + 1e-4 * a * slope && wq < RESACC && clm.value <= CLMAX_MIN + CLMAX_NEAR
    # the low-speed maximum lift of the trial outline (one polar), only when the design is near that bound
    sw = stall_sweep(clm.astall); rq = jx_clmax([outline_of(Lq.nodes)]; a0=sw.a0, a1=sw.a1)[1]
    say(@sprintf("         low-speed C_L max %.4f at %.2f deg (%s); bound %.4f; predicted change %+.4f, actual %+.4f", rq[1], rq[2], rq[3], CLMAX_MIN, a * clslope, rq[1] - clm.value))
    (isfinite(rq[1]) && rq[1] >= min(CLMAX_MIN, clm.value) - CLMAX_TOL) ? (clmq = (value=rq[1], astall=rq[2], age=0)) : (okf = false)
end
# (2 Dec 2026) leading-edge stall: the trial's sharpness (geometry) and pressure-difference-rule lift (inviscid, the workers)
if okf && SHARP_ON
    dyq = le_sharpness(outline_of(Lq.nodes)...)
    dyq >= min(DY_MIN, DYNOW[]) - DY_TOL || (okf = false; say(@sprintf("         leading-edge sharpness %.4f %% chord is below its bound %.4f %%; shorter step", 100dyq, 100DY_MIN)))
end
if okf && PDR_ON && JQ[] < JC[] + 1e-4 * a * slope && wq < RESACC
    rpq = jx_pdr([outline_of(Lq.nodes)])[1]
    say(@sprintf("         pressure-difference-rule C_L %.4f at %.3f deg; bound %.4f; predicted change %+.4f, actual %+.4f", rpq[1], rpq[2], PDR_MIN, a * PD_SLOPE[], rpq[1] - PDNOW[]))
    (isfinite(rpq[1]) && rpq[1] >= min(PDR_MIN, PDNOW[]) - PDR_TOL) || (okf = false)
end
if okf && SEP_ON && JQ[] < JC[] + 1e-4 * a * slope && wq < RESACC                           # (2 Dec 2026) the trial's off-design separation
    rsq = jx_sep([outline_of(Lq.nodes)])[1]
    say(@sprintf("         off-design separation sensor %.5f at %.3f deg (%s); bound %.4f; predicted change %+.5f, actual %+.5f", rsq[1], rsq[2], rsq[3], SEP_MAX,
        a * SEP_SLOPE[], rsq[1] - SEPNOW[]))
    (isfinite(rsq[1]) && rsq[1] <= max(SEP_MAX, SEPNOW[]) + SEP_TOL) || (okf = false)
end
cviol = ctrl_violated(); cprog = Float64[]; rsh = min(1.0, offmax > a ? a / offmax : 1.0)    # ctrlrestore (3 Dec 2026)
if okf && CTRL_ON && (JQ[] < JC[] + 1e-4 * a * slope || cviol) && wq < RESACC                # (2 Dec 2026) the trial's control power
    qo_ = ctrl_outline(with_P(SPL[], SP_TRIAL[])); idq = [jx_submit(qo_..., ctrl_par(c)) for c in CTRL]
    for (k, c) in enumerate(CTRL)
        rq_ = ctrl_parse(jx_collect(idq[k]))
        say(@sprintf("         %s: separation %.5f at %+.3f deg (%s); limit %.5f; predicted change %+.5f, actual %+.5f", c.name, rq_.value, rq_.alpha, rq_.status,
            c.lmax, RESTJOINT ? a * c.slope[] + rsh * get(POFF, c.name, 0.0) : a * c.slope[], rq_.value - c.now[]))
        (isfinite(rq_.value) ? rq_.value <= (isfinite(c.now[]) ? max(c.lmax, c.now[]) : c.lmax) + CTRL_TOL : !isfinite(c.now[])) || (okf = false)
        (cviol && isfinite(c.now[]) && c.now[] > c.lmax) && push!(cprog, isfinite(rq_.value) ? (c.now[] - rq_.value) / (rsh * (c.now[] - c.lmax)) : -Inf)
    end
    if CTRL_PDR > 0                                                                        # (2 Dec 2026, Amendment 3) the trial's rule
        idp = [jx_submit(qo_..., ctrl_ppar(c)) for c in CTRL]
        for (k, c) in enumerate(CTRL)
            rp_ = ctrl_parse(jx_collect(idp[k]))
            say(@sprintf("         %s: rule lift %.5f at %+.3f deg (%s); bound %.5f; predicted change %+.5f, actual %+.5f", c.pname, rp_.value, rp_.alpha, rp_.status,
                c.pmin[], RESTJOINT ? a * c.pslope[] + rsh * get(POFF, c.pname, 0.0) : a * c.pslope[], rp_.value - c.pnow[]))
            (isfinite(rp_.value) && rp_.value >= min(c.pmin[], isfinite(c.pnow[]) ? c.pnow[] : c.pmin[]) - CTRL_PDRTOL) || (okf = false)
            (cviol && isfinite(c.pnow[]) && c.pnow[] < c.pmin[]) && push!(cprog, isfinite(rp_.value) ? (rp_.value - c.pnow[]) / (rsh * (c.pmin[] - c.pnow[])) : -Inf)
        end
    end
end
bufq = nothing; bufrest = false                                 # the buffet point of the trial, only when the design is near that bound
if okf && BUFFET_ON && wq < RESACC && abs(clq - CLT) < max(1e-7, CLTOL)
    okf, bufq, bufrest = buffet_trial(Lq, xq, a, JQ[] < JC[] + 1e-4 * a * slope)
end
(BUFFET_ON && BUF_REDO[]) && break                               # the bound refused the trial and its gradient was corrected: a new direction
drok = JQ[] < JC[] + 1e-4 * a * slope
rshare = min(1.0, offmax > a ? a / offmax : 1.0)                  # cmrestore: this trial's share of the first-order return to the C_m bound
restok = CMRESTORE && CM_ON && cm < CMMIN - CMTOL && isfinite(cmq) && cmq - cm >= CMRESTFRAC * rshare * (CMMIN - cm)
crestok = cviol && !isempty(cprog) && minimum(cprog) >= CTRLRESTFRAC                     # ctrlrestore (3 Dec 2026)
if okf && (drok || bufrest || restok || crestok) && wq < RESACC && abs(clq - CLT) < max(1e-7, CLTOL)
    if !(drok || bufrest)
        restacc = true
        if restok
            rgain = (cmq - cm) / (rshare * (CMMIN - cm))
            say(@sprintf("         accepted for the moment (cmrestore): C_m %.6f -> %.6f, %.2f of its share of the return to the bound; C_D %+.3e", cm, cmq, rgain, cdq - cd))
        else
            rgain = minimum(cprog)
            say(@sprintf("         accepted for the moment (ctrlrestore): every violated control-power bound moved by at least %.2f of its share of the return; C_D %+.3e", rgain, cdq - cd))
        end
    end
    PARAM_SPLINE && (SP_ACC[] = copy(SP_TRIAL[]))                # param=spline: the accepted trial's control points
    EN_ON && (EN_CUR[] = en_trips(L.cond))                       # trans=en: the accepted trial's trips
    best = (Lq, xq, clq, cdq, (JQ[] - JC[]) / (a * slope), path, cmq, clmq, bufq); accepted = true; break
end
        a *= 0.4
    end
    if !accepted && BUFFET_ON && BUF_REDO[] && BUF_NREDO[] < 6
        BUF_NREDO[] += 1; BUF_REDO[] = false
        say("   the iteration is repeated with the corrected gradient of the growth rate")
        a = acap; cgstate = nothing; continue
    end
    if !accepted && cgused
        # the conjugate direction found no step the chord iteration could carry (opt_c_cg, iteration 61: failures down to
        # 4.8e-5 chord with a conjugate factor of 0.99): the next iteration starts again from the steepest descent
        say("   no acceptable step along the conjugate direction; the next iteration restarts from the steepest descent")
        cgstate = nothing; a = max(alast, 4 * amin); continue
    end
    if !accepted && METHOD == "sqp" && sqp_ready()
        say("   no acceptable step along the quadratic programme's solution; the memory is cleared and the next iteration starts from the smooth steepest descent")
        sqp_reset!(); a = max(alast, 4 * amin); continue
    end
    if !accepted; say("   no acceptable step down to the smallest size; stopping"); break; end
    Lq, xq, clq, cdq, ratio, path, cmq, clm = best
    BUFFET_ON && buffet_accept!(best[9], it)
    push!(drops, restacc ? NaN : (JC[] - JQ[]) / JC[])                # cmrestore: a step for the moment stops no run while it is among the last three
    qx, qy = outline_of(Lq.nodes); thq = max_thickness(qx, qy); rmq = range_min(qx, qy); tsm = min_thickness(qx, qy)
cm = CM_ON ? cmq : NaN
println(hio, join((it, cdq, clq, Lq.alpha, thq.t, thq.x, a, a * slope, JQ[] - JC[], trials, path, round(time() - t1; digits=1), rmq[1], tsm..., rmq[2], cm, clm.value, area_of(qx, qy), nose_radius(qx, qy)), ",") * (BUFFET_ON ? buffet_columns() : "") * (MP_ON ? join([@sprintf(",%.8f,%.5f", q.cd, q.alpha) for q in MPQ[]]) * @sprintf(",%.8f", JQ[]) : "")); flush(hio)
L, x, alpha, cl, cd = Lq, xq, Lq.alpha, clq, cdq; px, py = qx, qy
if MP_ON
    MP[] = MPQ[]
    say(@sprintf("   multipoint: objective %.8f (%+.3f %% of the start), C_D %.8f at the design point", JQ[], 100 * (JQ[] - J_START[]) / J_START[], cd),
        join([@sprintf("; %.8f at %s (%.5f deg)", MP[][k].cd, ptname(k), MP[][k].alpha) for k in eachindex(MPTS)]))
end
PARAM_SPLINE && (SPL[].P = copy(SP_ACC[]))                         # param=spline: the design curve of the accepted outline
save_iter(it, L, x, alpha, cl, cd, a)
EN_ON && say(@sprintf("              e^N transition: upper %.5f, lower %.5f", EN_CUR[]...))
say(@sprintf("iteration %2d: C_D %.8f (%+.3f %% of the start)  C_L %.9f  alpha %.5f deg  maximum thickness %.6f at x/c %.3f, smallest of the range %.6f at %.3f, smallest %.6f at %.3f  leading edge x %.1e  step %.2e  (%.0f s)", it, cd, 100 * (cd - cd_start) / cd_start, cl, alpha,
    thq.t, thq.x, rmq[1], rmq[2], tsm[1], tsm[2], leading_edge_x(px, py), a, time() - t1))
(CM_ON || CLMAX_ON || !isempty(STATIONS) || AMIN > 0 || ENVT > 0) && say(@sprintf("              C_m %.6f (bound %.6f)  low-speed C_L max %.4f (bound %.4f, evaluated %d iterations ago)  area %.6f (bound %.6f)  nose radius %.6f%s", cm, CMMIN, clm.value, CLMAX_MIN, clm.age, area_of(px, py), AMIN, nose_radius(px, py),
    join([@sprintf("  %s %.6f (bound %.6f)", s_.name, thickness_at(px, py, s_.x).t, s_.b) for s_ in STATIONS])) * (ENVT > 0 ? @sprintf("  envelope margin %.6f at x/c %.3f", envelope_min(px, py)...) : ""))
PARAM_SPLINE && say("              ", spline_state_line(SPL[]))
        cgstate = cgnew; alast = a
# the next step size. double: twice as long after a step that delivered. quad: the minimiser of the parabola through this
# step's predicted slope and actual change (ratio r: a / (2 (1 - r))), at most twice and at least 0.3 of this step
if restacc                                                    # cmrestore: a step for the moment keeps its size, twice it when C_m followed the model
    a = rgain >= 0.9 ? min(2a, amax) : a
elseif METHOD == "sqp"                                        # the trust radius, from the quadratic model's prediction (opt_sqp.jl)
    a = sqp_radius(a, acap, anat, ratio * a * slope / sqp_model(a, slope, anat), amin, amax)
elseif STEPRULE == "quad"
    a = ratio >= 0.95 ? min(2a, amax) : clamp(a / (2 * (1 - ratio)), 0.3a, min(2a, amax))
else
    ratio > 0.7 && (a = min(2a, amax))
end
# a size at which the chord iteration has just failed is not tried again for five iterations
failage += 1; failage <= 5 && (a = min(a, 0.75 * afail))
    BUFFET_ON && say(@sprintf("              buffet point: growth rate %+.5f U/c (bound %+.4f), St %.4f at %.4f deg, evaluated %d iterations ago", BUF[].sigma, BUF_MAX, BUF[].st, BUF[].alb, BUF[].age))
    if length(drops) >= 3 && sum(drops[end-2:end]) < stoprel && !(BUFFET_ON && buffet_violated()) && (CLT >= CLFINAL - 1e-12 || !gate_open())
        say(@sprintf("   C_D fell by less than %.1e (relative) over the last three iterations; stopping%s", stoprel,
            CLT < CLFINAL - 1e-12 ? @sprintf(" BELOW the final lift target (%.6f against %.6f): the clgate stayed shut", CLT, CLFINAL) : "")); break
    end
end
say(@sprintf("END %s: C_D %.8f at C_L %.9f, alpha %.5f deg; start %.8f; change %+.3f %%", tag, cd, cl, alpha, cd_start, 100 * (cd - cd_start) / cd_start))
MP_ON && say(@sprintf("END multipoint %s: objective %.8f (start %.8f, %+.3f %%); C_D %.8f at the design point (Mach %.4f)", tag, mpobj(cd, [m.cd for m in MP[]]), J_START[],
    100 * (mpobj(cd, [m.cd for m in MP[]]) - J_START[]) / J_START[], cd, L.mach), join([@sprintf("; %.8f at %s (%.5f deg)", MP[][k].cd, ptname(k), MP[][k].alpha) for k in eachindex(MPTS)]))
(CLMAX_ON || PDR_ON || SEP_ON || CTRL_ON) && jx_stop()
close(hio); close(logio)
