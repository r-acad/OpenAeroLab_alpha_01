# design.jl with CAVITATING operating points (25 Nov 2026). A point is wetted when its baseline state was solved in wetted
# mode (wet=1 among its saved arguments) and cavitating otherwise: its flow is then solved with the vapour (the steady solver's
# cavitating settings), its adjoints are those of the full system, and its vapour volume V_k can enter the problem:
#   objective  sum_k w_k C_D,k  +  sum_k v_k C_D,k0 V_k / V_k0     (vweights: v_k, default 0; a 1 % smaller cavity then counts as
#                                                                    v_k times 1 % of that point's baseline drag)
#   constraint V_k <= vmax_k                                        (vmax: a number, base, x<f>: f times the baseline's, none)
# A cavitating point takes no limit on the suction peak by default (the pressure sits at the vapour pressure there). The
# operator options of the first cavitating point are used for every point. Everything else is design.jl, whose text follows.
#   extra keys: vweights, vmax, ccfl (50), cgrowth (1.3), cramp (200), csteps (150), ctol (1e-8): the cavitating points' flow solves
#
# Multi-point wetted section optimiser on the port (24 Nov 2026): ONE section, several operating points (incidence, Reynolds
# number), each with its own lift target and its own limit on the suction peak (the cavitation-inception margin of that point:
# the smooth minimum of the wall Cp stays above -sigma of that point), a weighted sum of the drags as the objective, and
# thickness bounds on the section. This is the cavitation-bucket problem: a nose that keeps its suction peak at the high-lift
# point and a roof-top that stays above the vapour pressure at the high-speed point.
#
#   minimise sum_k w_k C_D,k(x)   subject to   C_L,k(x) = C_L,k*,   Cp_min,k(x) >= cp_bound,k,   t_j(x) >= t_j*,
#
# Design variables x: Hicks-Henne bumps along the baseline's wall normals on the two sides (heights in chords; the SAME for
# every point: the meshes of the points hold the section in the same frame, checked) and, per point, the pitch of the section
# about its trailing edge (radians, nose up), which trims that point's lift. Every design of a point is that point's BASELINE
# mesh displaced by the sum of its variables' fields. Flow, gradients, the quadratic programme, the acceptance rule and the
# Hessian model are those of cav_opt.jl (single point), applied per point: with one point this driver is that one.
#
#   julia --startup-file=no --threads=8 --project=src design.jl <run tag> points=<tag>,<tag>,... [key=value ...]
#   keys: points (the baselines: converged wetted states on meshes with the same wall nodes), weights (equal; normalised to 1),
#         cl (per point: a number, or base: the baseline's), cpmin (per point: a number, base: the baseline's smooth minimum, x<f>: f times it,
#         or none: no limit at that point), iters (15), upper and lower (bump centres x/c), tstations (0.1,0.3,0.5,0.7,0.9),
#         tfrac (1.0), beta (200), box (0.25), sbump (1e-3 chord), spitch (5e-3 rad), tol (1e-9), decay (0.5), fcfl (1e3),
#         fgrowth (3), fsteps (25), fquick (1: flows without vapour by full Newton steps first, cav_lin.jl settle!; 0: by the march alone), vtol (1e-3), parallel (1: the points as concurrent tasks), resume (<run tag>:<iteration>); options of the baselines' runs may be overridden
#         fcflmax (1e6; 11 Dec 2026, lead): the WETTED flows' largest pseudo-time CFL number (newton!'s default 1e6, unchanged by default). At
#               1e6 the design flows contract by about 0.72 a step near the end (development notes, vt03 / vt10: 39-50 steps a flow); the baselines'
#               finishes (cflmax 1e8) went superlinear past it,
#         qpsolver (hildreth | ipm; 11 Dec 2026, lead): the QP of each trial by Hildreth's dual ascent (default, unchanged) or by a primal-dual
#               interior-point method on the same elastic problem (its step never leaves the box; ac75z: Hildreth's left it 2.13 times),
#         gradh (3e-6: the step of the gradients' mesh derivative, in the scaled variables; 1e-3 until 31 December 2026, which jumps over switches of the equations), gradscan (<h1,h2,...>: the gradients for these steps compared, no design step),
#         fdcheck (<i>:<d>,...: variable i's gradient entries against the difference of two flows converged again at +-d, no design step)
#         soc (0 | 1: a trial refused for its constraint violation is corrected once, with the constraints' curvature along the step, before the box is halved),
#         wdiag (0 | 1: the flow solves' Newton steps with cav_lin.jl's repair of the turbulence rows' negative own diagonal entries),
#         boxmax (8: the cap of the box's growth), boxlearn (0 | 1: the cap falls to half of any box at which a trial's flow did not converge),
#         abound (0 | 1: the cavitating flows' Newton steps with cav_lin.jl's active set for the composition's bounds),
#         morph (0 | n, 26 Nov 2026: a cavitating point's flow follows the shape in physical time, n shapes for a wall displacement of mref (1e-4)
#               chords, one time step of mdt (0.05) chord times per shape, then a growing time step: for real water; no predictor, no search),
#         mtdamp (0 | n: a failed iteration of those tried at up to n halvings; newton!'s tdamp), mtlocal, mtabound, mtshort (0 | 1: newton!'s tlocal, tabound, tshort),
#         mtnewton (0 | n) and mtutol (5e-3), 26 Nov 2026: with morph, every time step is corrected and re-linearised up to n times until its own
#               residual is below mtutol (cav_lin.jl: tcorr, tutol, tnewton): needed in real water (rwn_0990),
#         eval (<run tag>:<iteration>: no optimisation: that design, computed on these baselines),
#         pred (1 | 0, 26 Nov 2026: with 0 a cavitating point's trial flow starts from its last state on the new mesh, without the linear
#               predictor: in real water the predicted state is far out of balance at the cavity's end), lsfail and tprec (cav_lin.jl),
#         pupdate (0 | 1) and lsfree (0 | n), 26 Nov 2026: cav_lin.jl's step applied in pressure and the suspension of a failing search, as the
#         real-water continuation uses them (chain_rw_s.sh); with a real-water baseline give abound=1 ls=1 pupdate=1 lsfree=15,
#         ls (0 | 1: the cavitating flows with the line search on the summed measure, a failed search raising the CFL number),
#         trim (0 | n: fixed-lift trials: after a trial's flows each point's pitch is corrected up to n times, by the secant, until its lift is at its target)
#         trans (6 Dec 2026, cross-transfer item L3): FREE TRANSITION in the design. On when the first baseline was made with run_case.jl trans=en
#               (it carries the key; trans=off holds the baselines' trips instead). Every point's flow is then the fixed point of trips and
#               e^N reading (cav_trans.jl; keys entol (1e-5 chord), enpasses (8), enrelax (1.0), ncrit and en_mach as the baseline's, enh (1e-3); en_tmax as the baseline's or as given, 7 Dec 2026: run_case.jl's aft limit of the
#               trips, a reading behind it counts as the limit and a trip held at it does not follow the reading in the gradients),
#               each state travels with its own trips, the gradients are the coupled ones of cav_adjoint_en.jl (the trips follow the reading
#               along every variable) and the linear predictor moves flow and trips together. The points are then computed in turn
#               (the trips are global switches of the residual). Needs turb=sa baselines.
#         tmax (10 Dec 2026, cross-transfer item S2): <lo>[:<hi>], each a number (chords), seed (the baseline's), x<f> (f times it) or none:
#               the MAXIMUM THICKNESS of the section (its own frame: no pitch, no flap) not below lo and/or not above hi. The maximum is the
#               largest thickness (upper minus lower y, each side interpolated linearly on its first segment from the leading-edge node aft
#               that brackets the station) over the FIXED stations x = xa, xa + 1e-4, ..., xb (tmaxx=<xa>:<xb>, default 0.02:0.98); its
#               gradient is that station's thickness gradient: a subgradient of the maximum, smooth except where the arg-max station changes
#               (neighbouring stations' gradients differ by about 1e-4 relative). Chosen over a Kreisselmeier-Steinhauser maximum (no bias:
#               within about 1e-7 chord of the polyline's maximum) and over the polyline's vertex maximum (kinked with respect to chordwise
#               node motion wherever an upper and a lower node share an abscissa, as in every symmetric node layout),
#         area (10 Dec 2026, S2): seed | <number> | x<f>: the AREA enclosed by the wall nodes (shoelace formula) not below it. Both are rows of
#               the quadratic programme after the station thicknesses, geometry only, with exact (analytic) gradients,
#         geocheck (10 Dec 2026): <n>[:<amp>]: no flow, no design step: the geometric rows' values and analytic gradients against central
#               differences (step geoh, 1e-4 units) at the start design and n - 1 random designs (shape variables uniform in +-amp units,
#               default 2), written with the outlines to opt/<tag>/geocheck.jls; the run ends.
#         flap (10 Dec 2026, cross-transfer item A2): <x_hinge>[:<blend>[:<dmax_deg>]] (blend 0.05 chord, dmax 10 deg): A FLAP PER POINT, one more
#               variable per point after the pitches (its deflection in radians, trailing edge down positive; sflap, 5e-3 rad per unit). The
#               wall aft of the hinge is rotated exactly (cos, sin) about the hinge point, on the BASELINE section's camber line at x_hinge
#               (half-way between the surfaces, as JXfoil's deflect_flap with arc=:xfoil, yhinge=0.5), blended over x_hinge +- blend by the
#               quintic smoothstep of the baseline chordwise position (C2: no rotation ahead of x_h - blend, the full one aft of x_h + blend);
#               the rotation acts on the shaped section, the pitch field is added as before. The flap moves the trailing edge: the mesh then
#               also moves the wake cut's node pairs (both copies together) by the trailing edge's displacement faded over flapwake (1.0)
#               chord of the cut, each node's grid line faded over decay as the wall's. Bounds |delta_k| <= dmax: two geometric rows per
#               point. The flap of point k joins that point's mesh-moving variables in the gradients (as its pitch),
#         flapfix (10 Dec 2026, A2): <d1,d2,...> (degrees, one per point; needs flap): fixed deflections; the flaps are then not variables
#               (evaluation runs, e.g. iters=0),
#         param (10 Dec 2026, cross-transfer item S1): bump (default) | spline: the SPLINE OUTLINE of the transonic optimiser's paper-2 form as the
#               shape variables in place of the bumps: a clamped B-spline (design/spline_core.jl) of degree spline_degree (4) with
#               knots for sp_ncp (15) control points, intervals growing by sp_ratio (3) from the nose, the sp_dropup-th (1) upper knot from the
#               nose removed (14 control points), fitted to the first point's wall nodes (least squares, the two trailing-edge control points
#               fixed); each free control point moves along its fixed direction (the start curve's outward normal at its Greville
#               abscissa) by its variable times sspline (sbump's value, 1e-3 chord); each wall node keeps its fitted parameter u_i, so the
#               wall displacement is the curve's change at those parameters, B (P(z) - P0), zero at the start (the baseline mesh unchanged;
#               the nodes keep their fit residual). The geometric rows (station thicknesses, tmax, area) are evaluated on the curve at the
#               nodes' parameters. The chord is held by an equality row after the lifts: the curve's x at the start's leading-edge parameter
#               (linear in the control points, so the row has no curvature; the smallest x then moves at second order only, as with the
#               bumps; the transonic optimiser holds the smallest x and rescales instead). rmin=<chords> | naca:<t> (the NACA 4-digit leading-edge radius 1.1019 t^2;
#               none by default): the radius of curvature of the curve not below it, as rows at the kapslots (3) largest local maxima of
#               |curvature| (each 1/|kappa| - rmin, the gradient at the peak's parameter: exact, d kappa / du = 0 there); the radius is
#               held everywhere, convex and concave, as in the transonic optimiser. Each iteration's file carries the curve (spline=),
#               splinefrom=<definition.json | .jls> (11 Dec 2026, the one airfoil parametrisation of every solver; user: "We need to have exactly
#               the same geometry parameterization in all the solvers"): with param=spline, the curve is not fitted to the wall nodes but
#               read from a definition written by design/spline_define.jl: the BASE (one clamped B-spline of degree 4 with simple
#               knots holding the section to its tolerance, faired) and the DESIGN knots (the transonic form's 14 control points), the
#               design embedded exactly by knot refinement (spline_multilevel.jl): P(z) = Pf + T (z E), so every design is ONE B-spline
#               on the base's knots, with curvature and its arc-length derivative continuous. The baseline must be meshed ON the base
#               (its wall nodes within 1e-8 chord of it; refused otherwise), so the nodes carry no fit residual. The variables, the
#               directions E (the base's normals at the design's Greville abscissae), the curvature rows (ml_kappa_grad, through T) and
#               the leading-edge row (the design basis at the start's leading-edge parameter) are the design's; sp_ncp, sp_ratio and
#               sp_dropup are then unused (the definition fixes the knots). Each iteration's file also carries design=(definition, Uc, E,
#               free, zc). Without splinefrom the S1 path is unchanged. The JSON record (CMeshGen.read_airfoil_spline: degree, knots, control
#               points and the design block) is the canonical form, readable by every solver and stable across Julia versions; the .jls
#               also carries the definition's provenance and fit record (printed as NaN from a JSON record).
#         vgrad (10 Dec 2026, from item A2's gradient check): 0 | 1: VORTEX-CONSISTENT GRADIENTS. cav_lin.jl's far-field point vortex (the
#               baselines' key vortex > 0) has its strength G relaxed toward 0.5 U C_L outside the Newton system, so the exact Jacobian and
#               the adjoints hold G fixed and every flow row's gradient is the frozen-vortex one (n66T0f: the lift's 0.66 % low, a flap's drag
#               derivative 15 % high against re-converged flows). With vgrad=1, per point and gradient evaluation: one central difference
#               of the residual in G at G = 0.5 U C_L (the points in turn: the residual reads one global strength), a = 0.5 U dC_L/dG from
#               the lift's adjoint, then dC_L = dC_L,frozen / (1 - a) and every other flow row (the objective, Cp_min or each wall cell's
#               Cp, the vapour) dF = dF,frozen + 0.5 U (dF/dG) dC_L, dF/dG from that row's adjoint (with cpcell one more forward solve). No
#               row depends on G explicitly; the geometric rows and the flows' linear predictor are unchanged. Without a vortex the key
#               changes nothing. Use it for fdcheck and gradscan against re-converged flows and wherever a gradient is used without the
#               point's lift held: with every point's lift an equality row (as here always) the corrections are proportional to that
#               point's own lift row, and the fixed-lift optimum is the same with or without the key.
#         clw (12 Dec 2026, after ac75q iteration 1, development notes 02:09): <w> (default 1: unchanged): the lift rows' scales CS[1:K]
#               multiplied by w where the scales are fixed (the first gradients of the run, a resumed run's too). The lift rows then weigh w
#               times more in the QP, the merit viol(), the acceptance, the second-order correction and the box's growth alike; the trim's
#               lift tolerance (|C_L - C_L*| CS_k <= vtol) is w times tighter with them. Reason: with cpcell=1 the merit is the l1 sum of
#               ~1500 per-cell rows and six lift rows, so the QP planned the lifts away from their targets to cut suction (ac75q).
#         cpgroup (12 Dec 2026, same reason): 0 | 1 (needs cpcell=1 and qpsolver=ipm, refused otherwise): each bounded point's wall-cell
#               rows share ONE elastic slack in the QP (qp_ipm's grp), the epigraph form of "hard Cp_min >= bound": s_k (Cp_i - b_k) +
#               s_k A_i d + t_k >= 0, t_k >= 0, penalty cap t_k. Every row of point k has the one scale s_k = 1 / |gradient of the point's
#               lowest wall cell| at the state where the scales are fixed. The merit viol() counts each point's largest shortfall:
#               sum |equalities| + sum_k max(0, max_i -c_i over point k's rows) + sum of the other inequality rows' max(0, -c_i). The
#               equalities and the other inequality rows keep their own slacks; the QP still returns one multiplier per row. Each trial
#               line is followed by the per-point hard shortfall (bound - hard Cp_min, Cp units).
#         qpdump (12 Dec 2026): <dir> (relative to this file's folder unless absolute; default none): every QP instance and its solution
#               (B, g, A, rhs, NEQ, box, the grouping, d, the multipliers, QPINFO, the scales CS) serialized to <dir>/qp_<nnnn>.jls.
#               With clw != 1 or cpgroup=1 the QP's planned lift changes (its linear model, before any trim) are printed after it.
#         gw (12 Dec 2026, ac75r Amendment 1, review finding F2): <w> (default 1: unchanged): the scales of the leading-edge row (S1), the
#               station-thickness rows and the geometric rows after them (S2's maximum thickness and area, A2's flap bounds, S1's radius
#               rows), CS[K+1:NEQ] and CS[TROW+1:NCON], multiplied by w where the scales are fixed, after clw; the wall-cell and vapour
#               rows keep theirs. Reason: every row is elastic at one cap, and with clw=100 the QP shed the leading-edge row (-9.3e-5 chord)
#               and two thickness rows (-7.6e-7, -2.4e-6 chord) at ac75r_t1's iteration 1. With gw != 1 each accepted iteration prints
#               one line "R9GEO iteration=<it> le_row_chord=<v> thickness_margin_chord=<v> smallest_radius=<v> rmin=<v>" (none: no such row).
#         soctrim (12 Dec 2026, ac75r Amendment 1, F1): 0 | 1 (needs soc=1 and trim > 0, refused otherwise): the second-order-corrected
#               step's flows are trimmed to the target lifts by the trial's trim loop (the same pitch corrections and tolerance) before
#               they are evaluated, and the corrected step is then dh = zh - z. A line gives the corrections and every point's relative
#               lift error before the evaluation. Reason: an untrimmed corrected step can be accepted with its lifts off target.
#         csfrom (12 Dec 2026, ac75r Amendment 1, F5): <tag>:<iter> (needs cpgroup=1 and resume=, refused otherwise): the scales CS and
#               the grouped points' s_k (and their lowest cells) restored, bit for bit, from opt/<tag>/iter_<iter>.jls instead of being
#               fixed afresh at the resumed state; the file must have been written with cpgroup=1 and the same row layout, grouping,
#               clw and gw. With cpgroup=1 every iter_NN.jls holds them (fields cs, sk, skcell, grows, clw, gw); without cpgroup the
#               iteration files are as before.
include(joinpath(@__DIR__, "cav_adjoint.jl"))
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
list(k, d) = parse.(Float64, split(get(kv, k, d), ','))
srcs = String.(split(kv["points"], ',')); const K = length(srcs)
SS = [deserialize(joinpath(RESULTS, s, "state.jls")) for s in srcs]; PP = [S.par for S in SS]
GG = [Geo(S.X, S.Y, S.NIW, S.NIF, S.kind) for S in SS]; CC0 = [Cav(GG[k], PP[k]) for k in 1:K]
all(size(S.q) == size(SS[1].q) for S in SS) || error("the points' meshes have different sizes")
opkeys = ("comp_bound", "laminar_x", "production", "src_smooth", "upw_smooth", "upw_scalar", "upw_sdens", "mix_first", "muratio", "sst_guard", "nutinf", "upw_harm", "mo_smooth", "upw_sharm", "lim_smooth", "nuclei", "cond_cap", "rfloor")   # the operator's switches (not the run's settings)
opof(S) = (o = saved_options(S); [get(o, k, "") for k in opkeys])
all(opof(S) == opof(SS[1]) for S in SS) || println("WARNING: the baselines were made with different operator options; those of the first point are used for all")
const WET = [get(saved_options(S), "wet", "0") == "1" for S in SS]         # wetted points; the others carry a cavity
foreach(println, apply_options!(merge(saved_options(SS[something(findfirst(!, WET), 1)]), kv))); KS_BETA[] = num("beta", 200.0)   # the first cavitating point's options for all
out = joinpath(DESIGNS, tag); mkpath(out); logio = open(joinpath(out, "log.txt"), "a"); say(s...) = (println(s...); println(logio, s...); flush(stdout); flush(logio))
tolf = num("tol", 1e-9); decay = num("decay", 0.5); sb = num("sbump", 1e-3); sp = num("spitch", 5e-3)
const FCFL = num("fcfl", 1e3); const FCFLMAX = num("fcflmax", 1e6); const FGROWTH = num("fgrowth", 3.0); const FSTEPS = Int(num("fsteps", 25)); const FQUICK = num("fquick", 1) > 0; const NN = NQ * ncell(CC0[1])
const VTOL = num("vtol", 1e-3)                                            # feasibility tolerance on the scaled constraint violation
# gradh (8 Dec 2026): the step of the gradients' mesh derivative in the scaled variables (1e-3: with sbump 1e-3 a bump height of 1e-6 chord, the
# form of every design before this date; the adjoint check of 8 Dec found that step straddling a switch of the velocities' slope limiter at one cell)
const GRADH = num("gradh", 3e-6)
const VGRAD = num("vgrad", 0) > 0 && VORTEX[] > 0                       # (10 Dec 2026) the gradients with the far field's vortex following the lift (see the header)
const SOC = num("soc", 0) > 0                                            # a refused trial is corrected once (second-order correction) before the box is halved
const WDIAG = num("wdiag", 0) > 0                                        # the flows' Newton steps with the turbulence rows' negative own diagonal entries turned (cav_lin.jl)
const ABOUND = num("abound", 0) > 0                                      # the cavitating flows with cav_lin.jl's active set for the composition's bounds
const LSEARCH = num("ls", 0) > 0                                         # the cavitating flows with the line search on the summed measure and its CFL raise (cav_lin.jl: linesearch, merit=:l2, lsraise)
const PUPDATE = num("pupdate", 0) > 0                                    # the cavitating flows' steps applied in pressure (cav_lin.jl: pupdate), for real water
const FVERB = num("fverbose", 0) > 0                                    # the cavitating flows' Newton logs are printed (a diagnostic)
const MORPH = Int(num("morph", 0))                                      # morph=n: a cavitating point's trial flow follows the shape in physical time (see morphflow!)
const MTN = Int(num("mtnewton", 0)); const MTUTOL = num("mtutol", 5e-3); const MTDAMP = Int(num("mtdamp", 0)); const MTLOCAL = num("mtlocal", 0) > 0; const MTABOUND = num("mtabound", 0) > 0; const MTSHORT = num("mtshort", 0) > 0; const MTFLOOR = num("mtfloor", 1.0); const MTUREL = num("mturel", 0.0); const MCFLMIN = num("mcflmin", 0.02); const MGROWTH = num("mgrowth", 1.3); const MTKAP = num("mtkap", 0.0)   # (mgrowth: the settling march's growth of the time step, 3 with mturel: osw9g; mturel: newton!'s turel in both marches; mcflmin: the settling march's smallest time step, 26 Nov 2026) mtnewton=n: every time step of morphflow! corrected and re-linearised up to n times until its own residual is below mtutol (rwn_0990)
const MDT = num("mdt", 0.05); const MREF = num("mref", 1e-4)             # its time step (chord times), and the wall displacement (chords) that takes n steps
const ZOLD = Ref{Any}(nothing); const MORPHN = Ref(0)                   # the design the incoming state belongs to (set by the caller of flows!), and the last count of shape steps
const PRED = num("pred", 1) > 0                                           # pred=0: the cavitating points' trial flows start from the last state, without the linear predictor
const PKEEP = num("pkeep", 0.0)                                           # the cavitating flows' steps keep that fraction of a cell's pressure (cav_lin.jl: pkeep)
const CFLFEED = num("cflfeed", 0) > 0                                     # the cavitating flows' CFL number follows the l2 search down (cav_lin.jl: cflfeed)
const TPREC = num("tprec", 0.0)                                           # the cavitating flows' pseudo-time step with the sound speed cut at this many free-stream speeds (cav_lin.jl: tprec)
const LSFAIL = Int(num("lsfail", 0))                                     # with lsfree: the search suspended after this many poor outcomes in a row (cav_lin.jl: lsfail)
const LSFREE = Int(num("lsfree", 0))                                     # the search suspended for this many plain steps when it fails with nothing left to raise (cav_lin.jl: lsfree)
const BOXLEARN = num("boxlearn", 0) > 0                                  # a box at which a flow did not converge is not grown back to: the growth's cap falls to half of it
const TRIM = Int(num("trim", 0))                                         # fixed-lift trials: up to this many pitch corrections of each point after a trial's flows
const TRANS = get(merge(saved_options(SS[1]), kv), "trans", "") == "en"   # free transition in the design (see the header)
TRANS && include(joinpath(@__DIR__, "cav_adjoint_en.jl"))
TRANS && !TRIP_ON[] && error("trans=en: the baselines carry no trips (make them with run_case.jl trans=en)")
TRANS && any(g -> g.NH > 0, GG) && !wall_keys() && error("trans=en on a C+H mesh (NH > 0) needs a wall key (wallp, wallv or wallt): with none, the e^N reading takes the cells of row 1, which lie below the wall there (W1.12 step 2 review, finding 2)")
# (W1.12 step 2 review) the states this run writes (state_<k>, failed_<k>, eval's) carry the accuracy keys given on its command line (cav_lin.jl
# apply_options!: tconv ... vlsq) over the baseline's arguments, so that the tools read them under the residual the run used; with none given,
# the baseline's arguments exactly as before.
const RUNKEYS = [key for key in ("tconv", "tdiff", "cutfix", "bface", "wallp", "wallv", "wallt", "vlsq") if haskey(kv, key)]
runargs(k) = isempty(RUNKEYS) ? [a for a in SS[k].args[2:end] if occursin('=', a)] :
    vcat([a for a in SS[k].args[2:end] if occursin('=', a) && !(split(a, '=')[1] in RUNKEYS)], [string(key, "=", kv[key]) for key in RUNKEYS])
const ENTOL = num("entol", 1e-5); const ENPASS = Int(num("enpasses", 8)); const ENRELAX = num("enrelax", 1.0); const ENH = num("enh", 1e-3)
const NCRIT = parse(Float64, get(merge(saved_options(SS[1]), kv), "ncrit", "9")); const ENMACH = parse(Float64, get(merge(saved_options(SS[1]), kv), "en_mach", "0.02"))
const ENTMAX = parse(Float64, get(merge(saved_options(SS[1]), kv), "en_tmax", "1.0")); rcap(x) = ENTMAX < 1.0 ? min(x, ENTMAX) : x   # the aft limit of the trips (1.0: none)
const TRIPOF = IdDict{Any,Tuple{Float64,Float64}}()                        # the trips each state array belongs to (a state without an entry: its point's baseline trips)
const DTPRED = [(0.0, 0.0) for _ in 1:K]; const ENNOTE = fill("", K)       # the predictor's change of each point's trips (taken by `predicted`); a note of each point's last loop
basetrips(k) = (o = saved_options(SS[k]); (parse(Float64, get(o, "trip_upper", "0.5")), parse(Float64, get(o, "trip_lower", "0.5"))))
tripsof(k, q) = get(TRIPOF, q, basetrips(k)); settrips!(t) = (TRIP_UPPER[] = t[1]; TRIP_LOWER[] = t[2]; nothing)
tripargs(k, q) = TRANS ? ["trans=en", string("trip_ramp=", TRIP_RAMP[]), string("ncrit=", NCRIT), string("en_mach=", ENMACH), string("trip_upper=", tripsof(k, q)[1]), string("trip_lower=", tripsof(k, q)[2]), (ENTMAX < 1.0 ? [string("en_tmax=", ENTMAX)] : String[])...] : String[]   # the saved state restarts as the design ran (keys given to the optimiser are not in the baseline's arguments)
const PARALLEL = num("parallel", 1) > 0 && !TRANS                         # the points' flows and gradients as concurrent tasks (not with free transition)
const KEEP = [k for k in 1:NN if (k - 1) % NQ + 1 != 4]                    # wetted mode: no vapour unknown
const KEEPK = [WET[k] ? KEEP : collect(1:NN) for k in 1:K]                 # the unknowns of each point's system
const CCFL = num("ccfl", 50.0); const CGROWTH = num("cgrowth", 1.3); const CRAMP = num("cramp", 200.0); const CSTEPS = Int(num("csteps", 150)); const CTOL = num("ctol", 1e-8)   # the cavitating points' flow solves

# ---- the design space ---------------------------------------------------------------------------------------------------------------
xu = list("upper", "0.005,0.01,0.02,0.04,0.08,0.15,0.25,0.4,0.55,0.7,0.85,0.95"); xl = list("lower", "0.005,0.01,0.02,0.04,0.08,0.15,0.25,0.4,0.55,0.7,0.85,0.95")
xw, yw, _, _ = wall_nodes(GG[1]); xt, yt = xw[1], yw[1]
for k in 2:K                                                               # one section: the wall nodes of every point's mesh in the same frame
    xk, yk, _, _ = wall_nodes(GG[k]); e = max(maximum(abs, xk .- xw), maximum(abs, yk .- yw))
    e < 1e-9 || error(@sprintf("the wall nodes of point %d differ from the first point's by %.2e chord: not the same section in the same frame", k, e))
end
fields = Tuple{Vector{Float64},Vector{Float64}}[]; vnames = String[]; scale = Float64[]
# S1 (10 Dec 2026, cross-transfer item S1): param=spline (see the header): a clamped B-spline fitted to the baseline's wall nodes, its free
# control points the shape variables, each wall node at its fitted parameter
const SPLINE = get(kv, "param", "bump") == "spline"; get(kv, "param", "bump") in ("bump", "spline") || error("param=bump | spline")
SPLINE && include(joinpath(@__DIR__, "..", "shared", "curves", "spline_core.jl"))
const SPDEG = Int(num("spline_degree", 4)); const SPNCP = Int(num("sp_ncp", 15)); const SPRATIO = num("sp_ratio", 3.0); const SPDROP = Int(num("sp_dropup", 1)); const SSP = num("sspline", sb)
# splinefrom (11 Dec 2026, the one airfoil parametrisation; user: "We need to have exactly the same geometry parameterization in all the
# solvers ... Remesh on the pure spline"): the definition written by design/spline_define.jl, a two-level B-spline: the BASE (one
# clamped B-spline of degree 4 holding the given section to its stated tolerance, faired) and the DESIGN knots of the transonic
# optimiser's final form (14 control points), embedded exactly (spline_multilevel.jl). The baselines' meshes must be built on the base
# (their wall nodes on the curve to 1e-8 chord; refused otherwise): each design is ONE B-spline on the base's knots, P(z) = Pf + T (z E),
# curvature and its arc-length derivative continuous for every z; the wall nodes keep their parameters on it (no fit residual).
const SPFROM = get(kv, "splinefrom", ""); const SPML = SPLINE && !isempty(SPFROM)
(!isempty(SPFROM) && !SPLINE) && error("splinefrom needs param=spline")
SPML && include(joinpath(@__DIR__, "..", "shared", "curves", "spline_multilevel.jl"))
"""(splinefrom) The two-level definition as (spline = (p, U, P), design = (Uc, free), ...): the .jls of spline_define.jl as stored, or its
canonical JSON record read by the shared module (CMeshGen.read_airfoil_spline; one-geometry plan stage S2, 11 Dec 2026), which gives the
same numbers (its write-read round trip is exact)."""
function splinefrom_definition(path)
    endswith(lowercase(path), ".json") || return deserialize(path)
    isdefined(CMeshGen, :read_airfoil_spline) || error("splinefrom: this CMeshGen cannot read a JSON definition (one-geometry stage S2 not installed)")
    B = CMeshGen.read_airfoil_spline(path)
    B.design === nothing && error("splinefrom: ", path, " has no design block (not a two-level definition)")
    (; spline=(p=B.p, U=B.U, P=B.P), design=(Uc=B.design.Uc, free=B.design.free))
end
"(S1) The design curve fitted to the baseline's wall nodes (or, with splinefrom, the definition's base), the nodes' parameters on it, the distances, the curve's nodes."
function spline_build()
    hypot(xw[1] - xw[end], yw[1] - yw[end]) < 1e-12 || error("param=spline needs a sharp trailing edge")
    if SPML
        d = splinefrom_definition(SPFROM); hasproperty(d, :spline) && hasproperty(d, :design) || error("splinefrom: ", SPFROM, " is not a two-level definition (spline_define.jl)")
        ml = ml_from_definition(d); S = SplineDesign(ml.Sf.p, copy(ml.Sf.U), copy(ml.Sf.P))
        ml.free == collect(d.design.free) || error("splinefrom: the definition's free control points ", d.design.free, " are not the design's ", ml.free)
        set_params!(S, point_params(S, xw, yw)); qx, qy = spline_nodes(S); efit = maximum(hypot.(qx .- xw, qy .- yw))
        efit <= 1e-8 || error(@sprintf("splinefrom: the baseline's wall nodes lie up to %.2e chord from the definition's curve (at most 1e-8): mesh the baselines on the definition's .dat", efit))
        return (; S, dfit=(hasproperty(d, :fit) ? d.fit.dsrc : NaN), efit, qx, qy, ml, def=d)
    end
    xd, yd = dense_resample(xw, yw)
    S, dfit = spline_fit(xd, yd; p=SPDEG, ends=((xw[1], yw[1]), (xw[end], yw[end])), ncp=SPNCP, ratio=SPRATIO, dropup=SPDROP)
    set_params!(S, point_params(S, xw, yw)); qx, qy = spline_nodes(S)
    (; S, dfit, efit=maximum(hypot.(qx .- xw, qy .- yw)), qx, qy)
end
const SPD = SPLINE ? spline_build() : nothing
const SPJ = SPLINE ? (SPML ? copy(SPD.ml.free) : collect(2:ncp(SPD.S)-1)) : Int[]   # the free control points (the two trailing-edge ends fixed; splinefrom: the design's)
"(splinefrom) The design's control-point displacements (one per design control point, chords) of the design z."
zdes(z) = (zc = zeros(ncp_design(SPD.ml)); for (v, j) in enumerate(SPJ); zc[j] = z[v] * scale[v]; end; zc)
if SPLINE && SPML
    let S = SPD.S, ml = SPD.ml, ule = spline_le(SPD.S).u, Bc = basis_matrix(SPD.ml.Uc, SPD.ml.Sf.p, ncp_design(SPD.ml), SPD.S.u)
        for j in SPJ                                                        # design control point j along its direction: the nodes move by N_j^c(u) E_j (exact)
            b = Vector(Bc[:, j]); push!(fields, (b .* ml.E[j, 1], b .* ml.E[j, 2])); xi = sum(ml.Uc[j+1:j+S.p]) / S.p
            push!(vnames, @sprintf("design control point %d (%s, x/c %.4f)", j, xi < ule ? "lower" : "upper", curve_point(S, xi)[1])); push!(scale, SSP)
        end
    end
elseif SPLINE
    let S = SPD.S, ule = spline_le(SPD.S).u
        for j in SPJ                                                        # control point j along its direction: the nodes move by B[:, j] E_j
            b = Vector(S.B[:, j]); push!(fields, (b .* S.E[j, 1], b .* S.E[j, 2])); xi = sum(S.U[j+1:j+S.p]) / S.p
            push!(vnames, @sprintf("control point %d (%s, x/c %.4f)", j, xi < ule ? "lower" : "upper", curve_point(S, xi)[1])); push!(scale, SSP)
        end
    end
else
    for xb in xu; push!(fields, bump(GG[1], xb, :upper)); push!(vnames, @sprintf("upper %.3f", xb)); push!(scale, sb); end
    for xb in xl; push!(fields, bump(GG[1], xb, :lower)); push!(vnames, @sprintf("lower %.3f", xb)); push!(scale, sb); end
end
const NS = length(fields); const pf = (yw .- yt, -(xw .- xt))            # the pitch field: nose up about the trailing edge, per radian
for k in 1:K; push!(vnames, "pitch of point $k"); push!(scale, sp); end
# A2 (10 Dec 2026): a flap per point (see the header): the hinge, the blend, the bound, fixed deflections
const FLAPW = haskey(kv, "flap") ? parse.(Float64, split(kv["flap"], ':')) : Float64[]; const FLAP = !isempty(FLAPW)
const XH = FLAP ? FLAPW[1] : NaN; const FBLEND = length(FLAPW) > 1 ? FLAPW[2] : 0.05; const FDMAX = deg2rad(length(FLAPW) > 2 ? FLAPW[3] : 10.0)
const FLAPFIX = haskey(kv, "flapfix") ? deg2rad.(list("flapfix", "")) : Float64[]; const FLAPVAR = FLAP && isempty(FLAPFIX)   # FLAPVAR: the flaps are design variables
(haskey(kv, "flapfix") && !FLAP) && error("flapfix needs flap=<x_hinge>[:<blend>[:<dmax_deg>]]"); length(FLAPFIX) in (0, K) || error("flapfix: one deflection per point")
FLAP && !(0 < XH < 1 && FBLEND >= 0 && XH - FBLEND > 0 && XH + FBLEND < 1) && error("flap: the hinge and its blend must lie inside the chord")
const SFLAP = num("sflap", 5e-3); const FWAKE = num("flapwake", 1.0)
if FLAPVAR
    for k in 1:K; push!(vnames, "flap of point $k"); push!(scale, SFLAP); end
end
n = NS + K + (FLAPVAR ? K : 0)
"(A2) The flap deflection of point k in the design z (radians, trailing edge down): its variable, its fixed value, or none."
flapang(z, k) = FLAPVAR ? z[NS+K+k] * scale[NS+K+k] : (isempty(FLAPFIX) ? 0.0 : FLAPFIX[k])
"(A2) The hinge point: x_hinge, half-way between the baseline's surfaces there (each interpolated linearly from the leading-edge node aft)."
function hinge_point()
    il = argmin(xw)
    yat(rng) = (k = findfirst(i -> (xw[rng[i]] - XH) * (xw[rng[i+1]] - XH) <= 0, 1:length(rng)-1); a = rng[k]; b = rng[k+1]; yw[a] + (yw[b] - yw[a]) * (XH - xw[a]) / (xw[b] - xw[a]))
    (XH, (yat(il:length(xw)) + yat(il:-1:1)) / 2)
end
const HINGE = FLAP ? hinge_point() : (NaN, NaN)
"""(A2) The flap's wall displacement for the deflection d (radians, trailing edge down) of the section whose wall nodes are (px, py): each
node rotated about HINGE by d, times the blend w (the quintic smoothstep of the baseline chordwise position over x_h +- blend; a step at
x_h without blend)."""
function flapfield(px, py, d)
    vx = zeros(length(px)); vy = zeros(length(px)); d == 0 && return vx, vy
    c = cos(d); s = sin(d); xh, yh = HINGE
    for m in eachindex(px)
        t = FBLEND > 0 ? clamp((xw[m] - (XH - FBLEND)) / (2FBLEND), 0.0, 1.0) : (xw[m] > XH ? 1.0 : 0.0)
        w = t^3 * (10 - 15t + 6t^2); w == 0 && continue
        rx = xh + (px[m] - xh) * c + (py[m] - yh) * s; ry = yh - (px[m] - xh) * s + (py[m] - yh) * c    # clockwise by d: the trailing edge down
        vx[m] = w * (rx - px[m]); vy[m] = w * (ry - py[m])
    end
    vx, vy
end
"""(A2) The mesh with the foil's wall nodes displaced by (vx, vy) when the trailing edge moves too (cav_adjoint.jl's `displaced` holds it):
each wall node's grid line as there (cubic fade over `decay`), and the wake cut's node pairs (i, NI + 2 - i: the lower and upper copies
together, so the cut stays matched) moved by the trailing edge's displacement faded (cubic) over `wdecay` chord of the cut's arc length,
each of their grid lines faded over `decay`."""
function displaced_te(G::Geo, vx, vy; decay=0.5, wdecay=1.0)
    (vx[1] == vx[end] && vy[1] == vy[end]) || error("the two trailing-edge copies must move together")
    X = copy(G.X); Y = copy(G.Y)
    function lineshift!(i, ex, ey)                                         # node column i moved by (ex, ey), faded along its grid line
        sd = 0.0
        for j in 1:G.NJ+1
            j > 1 && (sd += hypot(G.X[i, j] - G.X[i, j-1], G.Y[i, j] - G.Y[i, j-1])); t = min(sd / decay, 1.0); w = 1 - 3t^2 + 2t^3
            X[i, j] += ex * w; Y[i, j] += ey * w
        end
    end
    for (m, i) in enumerate(G.NIW+1:G.NIW+G.NIF+1)
        (vx[m] == 0 && vy[m] == 0) || lineshift!(i, vx[m], vy[m])
    end
    if vx[1] != 0 || vy[1] != 0
        sw = 0.0
        for i in G.NIW:-1:1                                                   # the lower copy of the cut from the trailing edge downstream
            sw += hypot(G.X[i, 1] - G.X[i+1, 1], G.Y[i, 1] - G.Y[i+1, 1]); t = min(sw / wdecay, 1.0); ww = 1 - 3t^2 + 2t^3
            ww == 0 && break
            lineshift!(i, ww * vx[1], ww * vy[1]); lineshift!(G.NI + 2 - i, ww * vx[1], ww * vy[1])
        end
    end
    Geo(X, Y, G.NIW, G.NIF, G.kind)
end
if FLAP
    for k in 1:K                                                           # the wake cut's copies must coincide for displaced_te
        e = maximum(max(abs(GG[k].X[i, 1] - GG[k].X[GG[k].NI+2-i, 1]), abs(GG[k].Y[i, 1] - GG[k].Y[GG[k].NI+2-i, 1])) for i in 1:GG[k].NIW+1)
        e < 1e-12 || error(@sprintf("flap: the wake cut's node copies of point %d differ by %.2e (a mesh without a matched cut)", k, e))
    end
end
"The wall displacement of the shape variables alone (the section in its own frame), of point k (with its pitch), and its mesh."
shape(z) = (sum(z[i] * scale[i] .* fields[i][1] for i in 1:NS), sum(z[i] * scale[i] .* fields[i][2] for i in 1:NS))
wall(z, k) = FLAP ? wallflap(z, k) : (s = shape(z); (s[1] .+ (z[NS+k] * scale[NS+k]) .* pf[1], s[2] .+ (z[NS+k] * scale[NS+k]) .* pf[2]))
"(A2) The wall displacement of point k with its flap: the shape, the flap's rotation of the shaped section, the pitch field."
function wallflap(z, k)
    s = shape(z); fx, fy = flapfield(xw .+ s[1], yw .+ s[2], flapang(z, k)); p = z[NS+k] * scale[NS+k]
    (s[1] .+ fx .+ p .* pf[1], s[2] .+ fy .+ p .* pf[2])
end
mesh(z, k) = FLAP ? displaced_te(GG[k], wall(z, k)...; decay, wdecay=FWAKE) : displaced(GG[k], wall(z, k)...; decay)
"The outline of a design in its own chord frame (no pitch)."
outline(z) = (s = shape(z); SPLINE ? (SPD.qx .+ s[1], SPD.qy .+ s[2]) : (xw .+ s[1], yw .+ s[2]))   # (S1: the curve at the nodes' parameters)
"(S1) The control points of the design z: the fitted ones moved along their directions."
function spP(z)
    SPML && return ml_P(SPD.ml, zdes(z))                                   # (splinefrom) one B-spline on the base's knots: Pf + T (z E)
    P = copy(SPD.S.P)
    for (v, j) in enumerate(SPJ); P[j, 1] += z[v] * scale[v] * SPD.S.E[j, 1]; P[j, 2] += z[v] * scale[v] * SPD.S.E[j, 2]; end
    P
end
spS(z) = with_P(SPD.S, spP(z))
const RMIN = let w = get(kv, "rmin", ""); isempty(w) ? 0.0 : startswith(w, "naca:") ? 1.1019 * parse(Float64, w[6:end])^2 : parse(Float64, w); end   # (S1) the radius-of-curvature bound
(RMIN > 0 && !SPLINE) && error("rmin needs param=spline"); RMIN < 0 && error("rmin must be positive")
const NKAP = Int(num("kapslots", 3)); const ULE0 = SPLINE ? spline_le(SPD.S).u : NaN; const LEX0 = SPLINE ? curve_point(SPD.S, ULE0)[1] : NaN   # (S1) curvature rows (the largest peaks); the start curve's leading-edge parameter and x
if SPLINE
    let S = SPD.S, mk = kappa_max(SPD.S), um = mk[1], km = mk[2], le = spline_le(SPD.S)
        # (11 Dec 2026) a JSON definition carries the curve and the design level only; the fit report stays in the .jls and the .out
        SPML ? say(@sprintf("param=spline, splinefrom=%s: the definition's base (degree %d, %d control points, simple knots, C%d; %s) carries the design form (%d control points, %d variables, %.0e chord per unit) embedded exactly by knot refinement; the baseline's %d wall nodes lie at most %.2e chord from the base",
                   SPFROM, S.p, ncp(S), S.p - 1, isnan(SPD.dfit) ? "its fit report is not in a JSON record" : @sprintf("its fit %.2e chord from the section", SPD.dfit),
                   ncp_design(SPD.ml), NS, SSP, length(xw), SPD.efit)) :
        say(@sprintf("param=spline: a clamped B-spline of degree %d with %d control points (%d variables, %.0e chord per unit; knots for sp_ncp %d, sp_ratio %.2f, sp_dropup %d) fitted to the baseline's %d wall nodes: largest distance %.2e chord (dense samples %.2e)",
            S.p, ncp(S), NS, SSP, SPNCP, SPRATIO, SPDROP, length(xw), SPD.efit, SPD.dfit))
        say(@sprintf("   the curve: smallest radius of curvature %.6f at x/c %.4f (%s), leading edge x %+.3e y %+.5f (held: an equality row); %s", 1 / abs(km), curve_point(S, um)[1], um < le.u ? "lower" : "upper", le.x, le.y,
            RMIN > 0 ? @sprintf("radius of curvature >= %.6f (rmin %s) at the %d largest peaks of |curvature|", RMIN, kv["rmin"], NKAP) : "no curvature bound (key rmin)"))
    end
end
"Thickness of the section at the stations (lower and upper side interpolated in x)."
tst = list("tstations", "0.1,0.3,0.5,0.7,0.9")
function thickness(z)
    xr, yr = outline(z); ile = argmin(xr)
    function at(rng, x0)
        k = findfirst(i -> (xr[rng[i]] - x0) * (xr[rng[i+1]] - x0) <= 0, 1:length(rng)-1); ia = rng[k]; ib = rng[k+1]
        yr[ia] + (yr[ib] - yr[ia]) * (x0 - xr[ia]) / (xr[ib] - xr[ia])
    end
    [at(ile:length(xr), x0) - at(1:ile, x0) for x0 in tst]
end
# ---- S2 (10 Dec 2026, cross-transfer item S2): the maximum thickness and the area, with exact gradients ------------------------------
"The outline's node displacements per unit of each shape variable (columns; the pitches and flaps do not move the outline)."
const FXS = reduce(hcat, [scale[i] .* fields[i][1] for i in 1:NS]); const FYS = reduce(hcat, [scale[i] .* fields[i][2] for i in 1:NS])
const ILE0 = argmin(outline(zeros(n))[1])                                 # the start outline's leading-edge node: both sides run from it aft
"""Thickness of the outline (xr, yr) at the chordwise station x0: upper minus lower y, each side interpolated linearly on its first
segment from the leading-edge node ILE0 aft that brackets x0; with grad, also its gradient with respect to the node coordinates
(the station fixed, the nodes' chordwise motion included)."""
function s2_station(xr, yr, x0; grad=false)
    N = length(xr); t = 0.0; gx = grad ? zeros(N) : Float64[]; gy = grad ? zeros(N) : Float64[]
    for (rng, sg) in ((ILE0:N, 1.0), (ILE0:-1:1, -1.0))
        k = findfirst(i -> (xr[rng[i]] - x0) * (xr[rng[i+1]] - x0) <= 0 && xr[rng[i+1]] != xr[rng[i]], 1:length(rng)-1)
        k === nothing && return (NaN, gx, gy)
        a = rng[k]; b = rng[k+1]; L = xr[b] - xr[a]; w = (x0 - xr[a]) / L; sl = (yr[b] - yr[a]) / L
        t += sg * (yr[a] + w * (yr[b] - yr[a]))
        if grad                                                          # y(x0) = y_a + w (y_b - y_a), w = (x0 - x_a) / (x_b - x_a)
            gy[a] += sg * (1 - w); gy[b] += sg * w; gx[a] -= sg * sl * (1 - w); gx[b] -= sg * sl * w
        end
    end
    t, gx, gy
end
const TMXR = haskey(kv, "tmaxx") ? Tuple(parse.(Float64, split(kv["tmaxx"], ':'))) : (0.02, 0.98)
const TMXS = collect(range(TMXR[1], TMXR[2]; step=1e-4))                   # the stations of the maximum thickness
"The maximum thickness of the outline over the stations TMXS, its gradient with respect to the node coordinates (that station's), and the station."
function s2_tmax(xr, yr; grad=true)
    best = -Inf; xb = NaN
    for x0 in TMXS
        t = s2_station(xr, yr, x0)[1]; t > best && (best = t; xb = x0)
    end
    t, gx, gy = s2_station(xr, yr, xb; grad); t, gx, gy, xb
end
"The area enclosed by the outline's nodes (shoelace formula, the sign of the start outline's orientation) and its gradient with respect to the node coordinates."
function s2_area(xr, yr; grad=true, sg=ASIGN)
    N = length(xr); s = 0.0
    for k in 1:N; j = k % N + 1; s += xr[k] * yr[j] - xr[j] * yr[k]; end
    grad || return (sg * s / 2, Float64[], Float64[])
    sg * s / 2, [sg / 2 * (yr[k%N+1] - yr[(k+N-2)%N+1]) for k in 1:N], [sg / 2 * (xr[(k+N-2)%N+1] - xr[k%N+1]) for k in 1:N]
end
const ASIGN = sign(s2_area(outline(zeros(n))...; grad=false, sg=2.0)[1])  # +1 counter-clockwise, -1 clockwise (the wall nodes run lower trailing edge -> nose -> upper)

# ---- targets, bounds, weights (from the baselines) ------------------------------------------------------------------------------
FB = [functionals(CC0[k], SS[k].q) for k in 1:K]
wts = haskey(kv, "weights") ? list("weights", "") : fill(1.0, K); length(wts) == K || error("weights: one per point"); wts ./= sum(wts)
word(key, k, d) = (v = split(get(kv, key, join(fill(d, K), ',')), ','); length(v) == K || error(key * ": one entry per point"); String(v[k]))
const CLT = [(w = word("cl", k, "base"); w == "base" ? FB[k].cl : parse(Float64, w)) for k in 1:K]
const CPCELL = num("cpcell", 0) > 0; const NWALL = GG[1].NIF              # cpcell: see below; the baseline's value is then its hard minimum
CPCELL && any(g -> g.NH > 0, GG) && error("cpcell=1 on a C+H mesh (NH > 0) is not supported: wall_cp gives every wall face (the base's too) against NWALL = NIF rows, and with no wall key the rows' derivatives take the cells of row 1, below the wall (W1.12 step 2 review, finding 2)")
basecp(k) = CPCELL ? FB[k].cpmin_hard : FB[k].cpmin
const CPB = [(w = word("cpmin", k, WET[k] ? "base" : "none"); w == "none" ? NaN : (w == "base" ? basecp(k) : (startswith(w, "x") ? parse(Float64, w[2:end]) * basecp(k) : parse(Float64, w)))) for k in 1:K]
const BND = [k for k in 1:K if !isnan(CPB[k])]                              # the points with a limit on the suction peak
const VWT = haskey(kv, "vweights") ? list("vweights", "") : zeros(K); length(VWT) == K || error("vweights: one per point")
const VB = [(w = word("vmax", k, "none"); (w == "none" || WET[k]) ? NaN : (w == "base" ? FB[k].vapour : (startswith(w, "x") ? parse(Float64, w[2:end]) * FB[k].vapour : parse(Float64, w)))) for k in 1:K]
const VBD = [k for k in 1:K if !isnan(VB[k])]                               # the cavitating points with a limit on the vapour volume
all(WET[k] || FB[k].vapour > 0 for k in 1:K) || error("a cavitating point's baseline has no vapour")
objective(Fs) = sum(wts[k] * Fs[k].cd for k in 1:K) + sum(Float64[VWT[k] * FB[k].cd * Fs[k].vapour / FB[k].vapour for k in 1:K if !WET[k]])
const TB = num("tfrac", 1.0) .* thickness(zeros(n)); const f0 = objective(FB)
# S2 (10 Dec 2026): the bounds on the maximum thickness and the area (NaN: none)
s2word(w, base) = w == "none" ? NaN : w == "seed" ? base : startswith(w, "x") ? parse(Float64, w[2:end]) * base : parse(Float64, w)
const TMXW = haskey(kv, "tmax") ? String.(split(kv["tmax"], ':')) : String[]
const TMX0 = isempty(TMXW) ? (NaN, NaN) : (r = s2_tmax(outline(zeros(n))...; grad=false); (r[1], r[4]))   # the baseline's maximum thickness and its station
const TMXLO = isempty(TMXW) ? NaN : s2word(TMXW[1], TMX0[1]); const TMXHI = length(TMXW) > 1 ? s2word(TMXW[2], TMX0[1]) : NaN
const AREA0 = haskey(kv, "area") ? s2_area(outline(zeros(n))...; grad=false)[1] : NaN; const AMIN = haskey(kv, "area") ? s2word(kv["area"], AREA0) : NaN
const GNAMES = vcat(isfinite(TMXLO) ? ["maximum thickness >= lower bound"] : String[], isfinite(TMXHI) ? ["maximum thickness <= upper bound"] : String[],
                    isfinite(AMIN) ? ["area >= bound"] : String[],
                    FLAPVAR ? reduce(vcat, [["flap of point $k <= dmax", "flap of point $k >= -dmax"] for k in 1:K]) : String[],
                    (SPLINE && RMIN > 0) ? ["radius of curvature at peak $r >= rmin" for r in 1:NKAP] : String[])   # the geometric rows after the station thicknesses
const NG = length(GNAMES)
"""The geometric rows after the station thicknesses: their values (>= 0 when met) and their gradients (rows x variables): S2's maximum
thickness (lower bound, upper bound) and area; A2's flap bounds (two per point); S1's radius of curvature at the NKAP largest local
maxima of |curvature| of the design curve (each 1/|kappa| - rmin; the gradient at the peak's fixed parameter, exact there since
d kappa / du = 0)."""
function georows(z)
    v = Float64[]; G = zeros(NG, n); NG == 0 && return v, G
    r = 0; xr, yr = outline(z)
    if isfinite(TMXLO) || isfinite(TMXHI)
        t, gx, gy, _ = s2_tmax(xr, yr); gz = FXS' * gx .+ FYS' * gy
        isfinite(TMXLO) && (r += 1; push!(v, t - TMXLO); G[r, 1:NS] = gz)
        isfinite(TMXHI) && (r += 1; push!(v, TMXHI - t); G[r, 1:NS] = -gz)
    end
    if isfinite(AMIN)
        a, gx, gy = s2_area(xr, yr); r += 1; push!(v, a - AMIN); G[r, 1:NS] = FXS' * gx .+ FYS' * gy
    end
    if FLAPVAR
        for k in 1:K
            d = flapang(z, k); i = NS + K + k
            r += 1; push!(v, FDMAX - d); G[r, i] = -scale[i]; r += 1; push!(v, d + FDMAX); G[r, i] = scale[i]
        end
    end
    if SPLINE && RMIN > 0
        S = spS(z); pk = kappa_peaks(S, 0.0)
        for m in 1:NKAP
            u, kap = pk[min(m, length(pk))]                                                 # (fewer peaks than slots: the last one repeated)
            gk = SPML ? ml_kappa_grad(SPD.ml, zdes(z), u) : spline_kappa_grad(S, u)          # (splinefrom: per design control point, through T)
            r += 1; push!(v, 1 / abs(kap) - RMIN)
            for (vv, j) in enumerate(SPJ); G[r, vv] = -sign(kap) / kap^2 * gk[j] * scale[vv]; end
        end
    end
    v, G
end
"""(S1, param=spline: the chord held, an equality row after the lifts) The curve's x at the start's leading-edge parameter ULE0 minus its start
value, and its gradient; none otherwise. Linear in the control points (exact, no curvature in the row); the leading edge (the smallest x)
then moves along x at second order only, as the bumps' leading edge does."""
lerow(z) = SPLINE ? [curve_point(spS(z), ULE0)[1] - LEX0] : Float64[]
legrad(z) = SPLINE ? le_grad(z) : zeros(0, n); const LENAMES = SPLINE ? ["leading edge x"] : String[]
"(S1) The gradient of lerow: the basis functions at ULE0 times the directions' x components (constant)."
function le_grad(z)
    if SPML                                                                 # (splinefrom) the design's basis at ULE0 times its directions' x components
        ml = SPD.ml; p = ml.Sf.p; D, k = basis_ders(ml.Uc, p, ncp_design(ml), ULE0, 0); g = zeros(1, n)
        for r in 0:p
            j = k - p + r; vv = findfirst(==(j), SPJ); vv === nothing || (g[1, vv] = scale[vv] * D[1, r+1] * ml.E[j, 1])
        end
        return g
    end
    S = SPD.S; D, k = basis_ders(S.U, S.p, ncp(S), ULE0, 0); g = zeros(1, n)
    for r in 0:S.p
        j = k - S.p + r; vv = findfirst(==(j), SPJ); vv === nothing || (g[1, vv] = scale[vv] * D[1, r+1] * S.E[j, 1])
    end
    g
end
"One line on the geometric rows of the design z (empty without any)."
function geoline(z)
    NG == 0 && return ""
    xr, yr = outline(z); parts = String[]
    if isfinite(TMXLO) || isfinite(TMXHI)
        r = s2_tmax(xr, yr; grad=false)
        push!(parts, @sprintf("maximum thickness %.6f at x/c %.4f%s%s", r[1], r[4], isfinite(TMXLO) ? @sprintf(" (>= %.6f)", TMXLO) : "", isfinite(TMXHI) ? @sprintf(" (<= %.6f)", TMXHI) : ""))
    end
    isfinite(AMIN) && push!(parts, @sprintf("area %.7f (>= %.7f)", s2_area(xr, yr; grad=false)[1], AMIN))
    FLAPVAR && push!(parts, "flaps " * join([@sprintf("%+.4f", rad2deg(flapang(z, k))) for k in 1:K], ", ") * @sprintf(" deg (|.| <= %.2f)", rad2deg(FDMAX)))
    if SPLINE && RMIN > 0
        S = spS(z); u, kap = kappa_max(S); le = spline_le(S)
        push!(parts, @sprintf("smallest radius of curvature %.6f at x/c %.4f %s (>= %.6f); leading edge x %+.2e", 1 / abs(kap), curve_point(S, u)[1], u < le.u ? "lower" : "upper", RMIN, le.x))
    end
    join(parts, "; ")
end
# cpcell=1 (25 Nov 2026): the limit on the suction peak as one constraint per wall cell, Cp_i >= bound for every foil cell of
# the point, in place of one constraint on the smooth minimum. Reason: the smooth minimum's linear model carries only the cells
# at today's peak, so a step that raises the pressure there and creates a new peak beside it is predicted feasible and then
# refused (opt_j_w1: predicted -1.15, found -1.72). Per cell, each pressure's own linear response is in the quadratic programme.
# The rows' gradients come from the state's sensitivities to the variables (one solve per variable with the factorisation the
# adjoints already made), not from an adjoint per cell. The bound is then on the hard minimum.
const NCP =[isnan(CPB[k]) ? 0 : (CPCELL ? NWALL : 1) for k in 1:K]         # rows of each point's suction-peak limit
const NLE = length(LENAMES)                                                 # (S1) equality rows after the lifts: the leading edge's chordwise position
const CPOFF = [K + NLE + sum(NCP[1:k-1]) for k in 1:K]                      # the row before each point's first suction-peak row
const NEQ = K + NLE; const NT = length(tst); const TROW = NEQ + sum(NCP) + length(VBD); const NCON = TROW + NT + NG   # TROW: the last row before the thickness rows; NG geometric rows after them (S2)

# ---- flow, functionals, gradients ---------------------------------------------------------------------------------------------------
const PLIMITED = Ref((0, 1.0))                                              # the last predicted state: cells limited, the strongest factor
"""The start state of a trial's flow: the last state q0 of point k moved by the linear predictor's change dq. Default: q0 + dq.
With pupdate=1 (real water) the change is applied as cav_lin.jl's Newton step is, cell by cell: each cell's change is
shortened so that its pressure moves by no more than one dynamic pressure, its velocity by no more than the free stream's speed
and its composition by no more than 0.3; the composition is kept in [0, 1], the density is the equation of state's at the
moved pressure and the new composition, k and omega move multiplicatively within a factor of three. Reason (opt_sw, 26 Nov
2026): at a density ratio of 43,197 the linear change of the density at the cavity's end is of the order of the liquid's
density; the first trial's start state had a density of 1.90 in a liquid cell and its residual was not a number."""
function predicted0(k, q0, dq)
    ((PRED && MORPH == 0) || WET[k]) || (PLIMITED[] = (0, 1.0); return copy(q0))            # pred=0: a cavitating point's trial starts from its last state
    (PUPDATE && !WET[k]) || return q0 .+ dq
    P = CC0[k].P; y = copy(q0); nlim = 0; smin = 1.0
    @inbounds for j in axes(y, 3), i in axes(y, 2)
        r = q0[1, i, j]; a = q0[4, i, j]; p = eos(P, r, a)[1]
        dp = eos(P, Dn(r, 1.0), Dn(a, 0.0))[1].d * dq[1, i, j] + eos(P, Dn(r, 0.0), Dn(a, 1.0))[1].d * dq[4, i, j]
        sc = min(1.0, P.qinf / max(abs(dp), 1e-300), P.U / max(hypot(dq[2, i, j], dq[3, i, j]), 1e-300), 0.3 / max(abs(dq[4, i, j]), 1e-300))
        sc < 1 && (nlim += 1; smin = min(smin, sc))
        y[4, i, j] = clamp(a + sc * dq[4, i, j], 0.0, 1.0); y[1, i, j] = rho_of(P, max(p + sc * dp, 0.6 * P.psm), y[4, i, j])
        y[2, i, j] = q0[2, i, j] + sc * dq[2, i, j]; y[3, i, j] = q0[3, i, j] + sc * dq[3, i, j]
        for m in 5:6; y[m, i, j] = q0[m, i, j] * exp(clamp(sc * dq[m, i, j] / q0[m, i, j], -log(3.0), log(3.0))); end
    end
    PLIMITED[] = (nlim, smin); y
end
"`predicted0`; with free transition the new state takes its source's trips moved by the predictor's change (at most 0.05 chord)."
function predicted(k, q0, dq)
    y = predicted0(k, q0, dq)
    if TRANS
        t = tripsof(k, q0); dt = DTPRED[k]; DTPRED[k] = (0.0, 0.0)
        TRIPOF[y] = (clamp(t[1] + clamp(dt[1], -0.05, 0.05), 0.005, ENTMAX), clamp(t[2] + clamp(dt[2], -0.05, 0.05), 0.005, ENTMAX))
    end
    y
end
"""morph=n (opt-in, 26 Nov 2026): the flow of a cavitating point is taken from the design its state belongs to (ZOLD) to the design z by
marching in physical time while the shape moves a little per time step (one implicit-Euler step of mdt chord times per
shape; n shapes for a largest wall displacement of mref chords, in proportion otherwise, between 2 and 4 n), and then on with
a growing time step to convergence. No predictor, no search, no remap. Reason: in real water every march that starts from a
state out of balance by a finite change fails, and a state near its own answer converges in about twenty time steps; a
cavitation number moved by 5e-4 per time step is followed without one refusal (rwz_0970: cav_lin.jl's sigstep). The same for
a shape."""
function morphflow!(C, z, k, q, ref, tk)
    z0 = ZOLD[]; nm = 0
    if z0 !== nothing
        w0 = wall(z0, k); w1 = wall(z, k); dmax = maximum(hypot.(w1[1] .- w0[1], w1[2] .- w0[2]))
        nm = dmax > 0 ? clamp(ceil(Int, MORPH * dmax / MREF), 2, 4 * MORPH) : 0
        for m in 1:nm-1
            Cm = on_mesh(CC0[k], mesh(z0 .+ (m / nm) .* (z .- z0), k))
            # one accepted time step per shape, up to four attempts (a refused step is retried at a third of the time step); if none is
            # accepted the flow does not follow the shape and the trial has failed (ev_w6_sw: every shape after the 34th refused,
            # a new cavity starting at the nose's suction spike)
            _, hm = newton!(Cm, q; steps=4, maxacc=1, cfl=MDT, growth=1.0, cflmax=MDT, cflmin=MDT / 27, trust=:mix, tol=0.0, ref, verbose=FVERB, tupdate=:log, tlim=3.0, timestep=:global, wdiag=WDIAG, abound=ABOUND, pupdate=PUPDATE, pkeep=PKEEP, tcorr=(MTN > 0 ? 1 : 0), tutol=(MTN > 0 ? MTUTOL : Inf), tnewton=MTN, tdamp=MTDAMP, tlocal=MTLOCAL, tabound=MTABOUND, tshort=MTSHORT, tfloor=MTFLOOR, turel=MTUREL, tkap=MTKAP)
            isempty(hm) && (MORPHN[] = -m; return Float64[])
        end
    end
    MORPHN[] = nm
    # the settling march: the time step grows only after a step whose residual fell (cflramp = the start step) and never falls below
    # 0.02 chord times (rwz_0970: grown whatever the residual did, it reached 1 with the cavity still moving and every step was refused)
    _, hist = newton!(C, q; steps=CSTEPS, cfl=MDT, growth=MGROWTH, cflmax=1e4, cflmin=min(MDT, MCFLMIN), cflramp=MDT, floorstop=8, trust=:mix, tol=tk, ref, verbose=FVERB, tupdate=:log, tlim=3.0, timestep=:global, wdiag=WDIAG, abound=ABOUND, pupdate=PUPDATE, pkeep=PKEEP, tcorr=(MTN > 0 ? 1 : 0), tutol=(MTN > 0 ? MTUTOL : Inf), tnewton=MTN, tdamp=MTDAMP, tlocal=MTLOCAL, tabound=MTABOUND, tshort=MTSHORT, tfloor=MTFLOOR, turel=MTUREL, tkap=MTKAP)
    hist
end
"""The strength of the far field's vortex (cav_lin.jl VORTEX_G) follows each flow's own lift: flows that run side by side have one each
(own_vortex), and each converged state keeps its own (VGOF, keyed by the state array, as TRIPOF), restored before that state's residual work
(gradients, tancheck). (10 Dec 2026: with one strength for all, six flows side by side pulled it between their lifts and five could not converge;
until 31 Dec they ran in turn.)"""
const VGOF = IdDict{Any,Float64}(); const VGLOCK = ReentrantLock()
"The points run in turn when the linear solves keep a factorisation (cav_lin.jl lsolve=reuse|reusemf): there is one record, LS_KEEP, that each march renews and the adjoint reads."
pts_serial() = K > 1 && LSOLVE[] !== :direct
vg_restore!(q) = (VORTEX[] > 0 && (g = lock(() -> get(VGOF, q, nothing), VGLOCK); g === nothing || (VORTEX_G[] = g)); nothing)
"Converge the flow of point k (wetted, or with its cavity) on the design's mesh from the state q (changed in place)."
function flow!(z, k, q)
    C = on_mesh(CC0[k], mesh(z, k)); ref = reference(C); t = time(); rows = WET[k] ? [1, 2, 3, 5, 6] : collect(1:NQ); tk = WET[k] ? tolf : CTOL
    TRANS && settrips!(tripsof(k, q))
    VORTEX[] > 0 && K > 1 && (VORTEX_G[] = 0.5 * C.P.U * loads(C, q).cl)            # the start residual with this state's own far field (as newton! sets it)
    r0 = maximum(norms(C, residual(C, q))[rows] ./ ref[rows])
    slowly() = newton!(C, q; steps=FSTEPS, cfl=FCFL, growth=FGROWTH, cflmax=FCFLMAX, tol=tk, ref, verbose=false, tupdate=:log, tlim=3.0, wet=true, wdiag=WDIAG)[2]
    march() = (MORPH > 0 && !WET[k]) ? (nothing, morphflow!(C, z, k, q, ref, tk)) : WET[k] ? (nothing, FQUICK ? settle!(slowly, C, q; tol=tk, ref, verbose=false, tupdate=:log, tlim=3.0, wdiag=WDIAG) : slowly()) :
              newton!(C, q; steps=CSTEPS, cfl=CCFL, growth=CGROWTH, cflramp=CRAMP, trust=:mix, tol=tk, ref, verbose=FVERB, tupdate=:log, tlim=3.0, wdiag=WDIAG, abound=ABOUND, linesearch=LSEARCH, merit=(LSEARCH ? :l2 : :max), lsraise=LSEARCH, pupdate=PUPDATE, lsfree=LSFREE, lsfail=LSFAIL, tprec=TPREC, cflfeed=CFLFEED, pkeep=PKEEP)
    _, hist = march(); gap = 0.0
    if TRANS                                                               # trips and flow to the fixed point of the e^N reading
        np = 0
        for pass in 1:ENPASS+1
            (isempty(hist) || hist[end] < tk) || (gap = Inf; break)        # a march that did not converge ends the loop (the trial fails)
            rd = trans_read(C, q; ncrit=NCRIT, mach=ENMACH); o = (TRIP_UPPER[], TRIP_LOWER[]); gap = max(abs(clamp(rd.upper, 0.005, ENTMAX) - o[1]), abs(clamp(rd.lower, 0.005, ENTMAX) - o[2]))
            (gap < ENTOL || pass > ENPASS) && break
            settrips!((clamp(o[1] + ENRELAX * (rcap(rd.upper) - o[1]), 0.005, ENTMAX), clamp(o[2] + ENRELAX * (rcap(rd.lower) - o[2]), 0.005, ENTMAX)))
            _, h2 = march(); append!(hist, h2); np += 1
        end
        TRIPOF[q] = (TRIP_UPPER[], TRIP_LOWER[]); ENNOTE[k] = @sprintf(", transition %.4f / %.4f (%d trip moves, gap %.1e)", TRIP_UPPER[], TRIP_LOWER[], np, gap)
    end
    r = isempty(hist) ? maximum(norms(C, residual(C, q))[rows] ./ ref[rows]) : hist[end]
    # a cavitating flow that did not converge (26 Nov 2026): where its residual sits, and the state kept for the usual tools
    # (opt/<tag>/failed_<k>.jls, the last one of each point; a start state for run_case.jl once copied to results/<name>/state.jls)
    if !(r < tk) && !WET[k] && all(isfinite, q)
        say("      point ", k, ": ", residual_report(C, q, ref; rows))
        serialize(joinpath(out, "failed_$k.jls"), (; q=copy(q), par=PP[k], X=C.G.X, Y=C.G.Y, NIW=GG[k].NIW, NIF=GG[k].NIF, kind=GG[k].kind, loads=loads(C, q), hist=Float64[],
            args=vcat([tag * "_failed_$k"], runargs(k))))
    end
    VORTEX[] > 0 && lock(() -> VGOF[q] = VORTEX_G[], VGLOCK)              # the strength this state's last residual was evaluated with
    C, r < tk && gap < ENTOL, length(hist), r, time() - t, r0
end
"""All points: the solver objects, whether every flow converged, and one line of numbers per point. The points are independent
(each has its own mesh, state and work arrays), so with more than one they run as concurrent tasks (key parallel=0: in turn)."""
function flows!(z, qs)
    FastLU.SHARE[] = PARALLEL && K > 1 && !pts_serial() ? K : 1          # the factorisations of the points at once share the threads
    res = if PARALLEL && K > 1 && !pts_serial()
        tasks = [Threads.@spawn own_vortex(() -> flow!(z, k, qs[k])) for k in 1:K]; [fetch(tk) for tk in tasks]
    else
        [flow!(z, k, qs[k]) for k in 1:K]
    end
    Any[r[1] for r in res], all(r[2] for r in res), join([@sprintf("point %d: %d steps from %.1e to %.1e, %.0f s%s", k, res[k][3], res[k][6], res[k][4], res[k][5], TRANS ? ENNOTE[k] : "") for k in 1:K], "; ")
end
"Objective (weighted drag) and unscaled constraints: c[1:K] = C_L,k - C_L,k* (equalities), then Cp_min,k - bound_k and the thickness margins (>= 0)."
function evaluate(z, Cs, qs)
    Fs = [functionals(Cs[k], qs[k]) for k in 1:K]; t = thickness(z)
    cprows = reduce(vcat, [CPCELL ? wall_cp(Cs[k], qs[k])[1] .- CPB[k] : [Fs[k].cpmin - CPB[k]] for k in BND]; init=Float64[])
    Fs, objective(Fs), vcat([Fs[k].cl - CLT[k] for k in 1:K], lerow(z), cprows, [(VB[k] - Fs[k].vapour) / FB[k].vapour for k in VBD], t .- TB, georows(z)[1])
end
"""Free transition (trans=en): the coupling of point k's state to its trips (cav_adjoint_en.jl's notation): U = dR/dt, V = dT/dq,
couple: a plain adjoint -> the coupled one, fwd: the coupled forward solve (J + U V') x = b on the kept unknowns, dtW: dT at fixed
flow between two displaced meshes (per unit of the variable), act: which trips follow the reading."""
function en_coupling(C, q, Ft, keep)
    t = (TRIP_UPPER[], TRIP_LOWER[]); act = [0.005 + 1e-9 < t[m] < ENTMAX - 1e-9 for m in 1:2]
    U = en_dRdt(C, q; h=ENH); V = en_dtdq(C, q; ncrit=NCRIT, mach=ENMACH); Z = zeros(NN, 2); Y = zeros(NN, 2)
    for m in 1:2
        act[m] || (V[:, m] .= 0); Z[keep, m] = Ft \ V[keep, m]; Y[keep, m] = Ft' \ U[keep, m]
    end
    M2 = [1.0 0.0; 0.0 1.0] .+ U' * Z; Mf = [1.0 0.0; 0.0 1.0] .+ V[keep, :]' * Y[keep, :]; Vk = V[keep, :]; Yk = Y[keep, :]
    couple(p) = p .- Z * (M2 \ (U' * p)); fwd(b) = (x = Ft' \ b; x .- Yk * (Mf \ (Vk' * x)))
    dtW(Cp, Cm, h2) = (tp = trans_read(Cp, q; ncrit=NCRIT, mach=ENMACH); tm = trans_read(Cm, q; ncrit=NCRIT, mach=ENMACH);
        [act[1] ? (tp.upper - tm.upper) / (2h2) : 0.0, act[2] ? (tp.lower - tm.lower) / (2h2) : 0.0])
    (; U, Vk, couple, fwd, dtW, act, M2)
end
"""One point's share of the gradients: the objective's gradient, its lift row, its Cp_min row, its vapour row, the predictor of its flow, the time of the factorisation and solves.
(vgrad) With dg, the residual's derivative with respect to the far field's vortex strength, the rows are the vortex-consistent ones (see the header)."""
function point_gradients(z, k, C, q, h; dg=nothing)
    TRANS && settrips!(tripsof(k, q)); vg_restore!(q)
    keep = KEEPK[k]; t1 = time(); J = jacobian(C, q); g = functional_gradients(C, q); Ft = direct_lu(sparse(transpose(J[keep, keep])))
    sol0(b) = (x = zeros(NN); x[keep] = Ft \ b[keep]; x)
    cpl = TRANS ? en_coupling(C, q, Ft, keep) : nothing; sol(b) = cpl === nothing ? sol0(b) : cpl.couple(sol0(b))
    fsol(b) = cpl === nothing ? Ft' \ b : cpl.fwd(b)                      # the forward solve on the kept unknowns (coupled with free transition)
    pcl, pcd, pcp = sol(g.cl), sol(g.cd), sol(g.cpmin); pv = WET[k] ? zeros(NN) : sol(g.vapour); ta = time() - t1
    ucl, ucd, ucp, uv = cpl === nothing ? (zeros(2), zeros(2), zeros(2), zeros(2)) : (cpl.U' * pcl, cpl.U' * pcd, cpl.U' * pcp, cpl.U' * pv)   # psi~ . U
    vars = FLAPVAR ? vcat(1:NS, NS + k, NS + K + k) : vcat(1:NS, NS + k); DR = zeros(length(keep), length(vars)); gfk = zeros(n); rcl = zeros(n); rcp = zeros(n); rv = zeros(n); DW = zeros(2, length(vars))
    on_own(z1) = (G1 = mesh(z1, k); Cav(G1, CC0[k].P, Work{Float64}(G1), CC0[k].wd, CC0[k].plan))      # (its own work arrays: the variables run side by side)
    function moved(m, i)
        zp = copy(z); zp[i] += h; zm = copy(z); zm[i] -= h
        Cp = on_own(zp); Rp = residual(Cp, q); Fp = functionals(Cp, q)
        Cm = on_own(zm); Rm = residual(Cm, q); Fm = functionals(Cm, q); dR = vec(Rp .- Rm) ./ (2h)
        dW = cpl === nothing ? zeros(2) : cpl.dtW(Cp, Cm, h); DW[:, m] = dW  # free transition: the reading's change at fixed flow, W e
        rv[i] = WET[k] ? 0.0 : (Fp.vapour - Fm.vapour) / (2h) - dot(pv, dR) - dot(uv, dW)          # d V_k / d z_i
        gfk[i] = wts[k] * ((Fp.cd - Fm.cd) / (2h) - dot(pcd, dR) - dot(ucd, dW)) + (WET[k] ? 0.0 : VWT[k] * FB[k].cd / FB[k].vapour * rv[i]); rcl[i] = (Fp.cl - Fm.cl) / (2h) - dot(pcl, dR) - dot(ucl, dW)
        rcp[i] = (Fp.cpmin - Fm.cpmin) / (2h) - dot(pcp, dR) - dot(ucp, dW); DR[:, m] = cpl === nothing ? dR[keep] : dR[keep] .+ cpl.U[keep, :] * dW   # with free transition: R_X e + U W e
    end
    if cpl === nothing; Threads.@threads for m in eachindex(vars); moved(m, vars[m]); end; else; foreach(m -> moved(m, vars[m]), eachindex(vars)); end   # (the reading of free transition uses shared settings)
    pred = d -> (x = zeros(NN); xk = fsol(-(DR * d[vars])); x[keep] = xk;                           # J dq = -dR/dz . d (coupled with free transition)
        cpl === nothing || (dt = cpl.Vk' * xk .+ DW * d[vars]; DTPRED[k] = (dt[1], dt[2])); reshape(x, size(q)))
    # cpcell: d Cp_i / d z for every foil cell, from the state's sensitivity to each variable (J dq/dz = -dR/dz) and the wall
    # pressure's dependence on its own cell's density and composition (the pressure of a cell does not depend on the mesh)
    rcpc = zeros(CPCELL && !isnan(CPB[k]) ? NWALL : 0, n); Dpw = nothing
    if size(rcpc, 1) > 0
        G = C.G; P = C.P; cols = G.NIW+1:G.NIW+G.NIF
        pr = [eos(P, Dn(q[1, i, 1], 1.0), Dn(q[4, i, 1], 0.0))[1].d for i in cols]; pa = [eos(P, Dn(q[1, i, 1], 0.0), Dn(q[4, i, 1], 1.0))[1].d for i in cols]
        Dpw = wall_keys() ? wall_flux_jacobian(C, q).pw[1:NWALL, :] : nothing   # (W1.12 step 2, cav_lin.jl wall_keys) the residual's wall pressure: its derivatives over
        XS = cpl === nothing ? Ft' \ (-DR) : nothing                             # all variables' solves together
        for (m, i) in enumerate(vars)                                           # its whole stencil, and its own dependence on the mesh (wall_cp on the displaced meshes)
            x = zeros(NN); x[keep] = XS === nothing ? fsol(-DR[:, m]) : view(XS, :, m)
            if Dpw !== nothing
                zp = copy(z); zp[i] += h; zm = copy(z); zm[i] -= h
                cpp = wall_cp(on_mesh(CC0[k], mesh(zp, k)), q)[1]; cpm = wall_cp(on_mesh(CC0[k], mesh(zm, k)), q)[1]; dx = Dpw * x
                for w in 1:NWALL; rcpc[w, i] = (cpp[w] - cpm[w]) / (2h) + dx[w] / P.qinf; end
                continue
            end
            for (w, ic) in enumerate(cols); rcpc[w, i] = (pr[w] * x[NQ*(ic-1)+1] + pa[w] * x[NQ*(ic-1)+4]) / P.qinf; end
        end
    end
    vg = (NaN, NaN)
    if dg !== nothing                                                       # vgrad (10 Dec 2026): G = 0.5 U C_L follows the lift
        c = 0.5 * C.P.U; a = -c * dot(pcl, dg)                                # a = 0.5 U dC_L/dG (no row depends on G explicitly; the reading of free
        rcl ./= (1 - a)                                                       # transition does not either): dC_L = dC_L,frozen / (1 - a)
        bcd = -c * dot(pcd, dg); bcp = -c * dot(pcp, dg); bv = WET[k] ? 0.0 : -c * dot(pv, dg)   # 0.5 U dF/dG of the other rows
        rv .+= bv .* rcl; rcp .+= bcp .* rcl
        gfk .+= (wts[k] * bcd + (WET[k] ? 0.0 : VWT[k] * FB[k].cd / FB[k].vapour * bv)) .* rcl
        if size(rcpc, 1) > 0                                                  # each wall cell's Cp: dq/dG by one forward solve
            xg = zeros(NN); xg[keep] = fsol(-dg[keep])
            if Dpw !== nothing                                                # (wall keys) through the residual's wall pressure (Dpw above)
                dxg = Dpw * xg; for w in 1:NWALL; rcpc[w, :] .+= (c * dxg[w] / C.P.qinf) .* rcl; end
            else
                for (w, ic) in enumerate(cols); rcpc[w, :] .+= (c * (pr[w] * xg[NQ*(ic-1)+1] + pa[w] * xg[NQ*(ic-1)+4]) / C.P.qinf) .* rcl; end
            end
        end
        vg = (a, bcd)
    end
    (; gfk, rcl, rcp, rcpc, rv, pred, ta, vg)
end
"""(vgrad) Each point's residual derivative with respect to the far field's vortex strength G, at G = 0.5 U C_L (its converged value),
by a central difference (exact up to rounding: the far field is quadratic in G); the points in turn, since the residual reads the
one global strength VORTEX_G, which is restored afterwards."""
function vortex_dR(Cs, qs)
    g0 = VORTEX_G[]; out = Vector{Any}(undef, K)
    for k in 1:K
        TRANS && settrips!(tripsof(k, qs[k]))
        P = Cs[k].P; Gk = 0.5 * P.U * loads(Cs[k], qs[k]).cl; dG = 1e-4 * max(abs(Gk), 0.5 * P.U * 1e-2)
        VORTEX_G[] = Gk + dG; Rp = residual(Cs[k], qs[k]); VORTEX_G[] = Gk - dG; Rm = residual(Cs[k], qs[k])
        out[k] = vec(Rp .- Rm) ./ (2dG)
    end
    VORTEX_G[] = g0; out
end
"""Gradients with respect to the scaled variables: of the weighted drag (vector) and of the unscaled constraints (rows); and
the linear predictors of the flows, d -> the change of each point's q along the step d. Per point one factorisation of the
transposed Jacobian and three solves; per point and variable that moves its mesh one central difference of the residual."""
function gradients(z, Cs, qs; h=GRADH)
    t = time(); DG = VGRAD ? vortex_dR(Cs, qs) : fill(nothing, K)         # (vgrad) the residuals' derivatives in the vortex strength
    FastLU.SHARE[] = PARALLEL && K > 1 && !pts_serial() ? K : 1
    res = if PARALLEL && K > 1 && !pts_serial()
        tasks = [Threads.@spawn own_vortex(() -> point_gradients(z, k, Cs[k], qs[k], h; dg=DG[k])) for k in 1:K]; [fetch(tk) for tk in tasks]
    else
        [point_gradients(z, k, Cs[k], qs[k], h; dg=DG[k]) for k in 1:K]
    end
    VGRAD && say("      vgrad (the far field's vortex following the lift): ", join([@sprintf("point %d: a = 0.5 U dC_L/dG %+.4e (lift rows x %.6f), 0.5 U dC_D/dG %+.4e", k, res[k].vg[1], 1 / (1 - res[k].vg[1]), res[k].vg[2]) for k in 1:K], "; "))
    gf = zeros(n); A = zeros(NCON, n); ta = 0.0; preds = Vector{Any}(undef, K)
    for k in 1:K
        gf .+= res[k].gfk; A[k, :] = res[k].rcl
        NCP[k] == 0 || (CPCELL ? (A[CPOFF[k]+1:CPOFF[k]+NCP[k], :] = res[k].rcpc) : (A[CPOFF[k]+1, :] = res[k].rcp))
        iv = findfirst(==(k), VBD); iv === nothing || (A[NEQ+sum(NCP)+iv, :] = -res[k].rv ./ FB[k].vapour)
        preds[k] = res[k].pred; ta += res[k].ta
    end
    for i in 1:NS                                                           # the thickness margins: the shape variables only
        zp = copy(z); zp[i] += h; zm = copy(z); zm[i] -= h; A[TROW+1:TROW+NT, i] = (thickness(zp) .- thickness(zm)) ./ (2h)
    end
    NLE > 0 && (A[K+1:NEQ, :] = legrad(z))                                  # (S1) the leading edge's position: exact
    NG > 0 && (A[TROW+NT+1:NCON, :] = georows(z)[2])                        # (S2) the geometric rows: exact
    gf, A, ta, time() - t, preds
end

# ---- the quadratic programme: minimise g.d + 1/2 d.B d, E d = e (the first neq rows of K), K d >= k (the rest), |d| <= box ---------
"Hildreth's dual ascent; the multipliers of the inequalities are kept in [0, cap] and of the equalities in [-cap, cap] (elastic)."
function qp(B, g, Kc, kk, neq, box; cap=1e4, sweeps=50000)
    nn = length(g); Kb = vcat(Kc, Matrix(1.0I, nn, nn), -Matrix(1.0I, nn, nn)); kb = vcat(kk, fill(-box, 2nn)); m = length(kb)
    Bi = inv(Symmetric(B)); BK = Bi * Kb'; M = [dot(view(Kb, i, :), view(BK, :, i)) for i in 1:m]; zdual = zeros(m); d = -Bi * g
    for sweep in 1:sweeps
        big = 0.0
        for i in 1:m
            M[i] > 1e-300 || continue
            del = (kb[i] - dot(view(Kb, i, :), d)) / M[i]; znew = i <= neq ? clamp(zdual[i] + del, -cap, cap) : clamp(zdual[i] + del, 0.0, i <= size(Kc, 1) ? cap : Inf)
            del = znew - zdual[i]; del == 0 && continue
            zdual[i] = znew; d .+= del .* view(BK, :, i); big = max(big, abs(del) * sqrt(M[i]))
        end
        big < 1e-12 && break
    end
    d, zdual[1:size(Kc, 1)]
end

# qpsolver=ipm (opt-in, 11 Dec 2026, lead): the same elastic QP as `qp`, solved by a primal-dual interior-point method instead of Hildreth's
# dual ascent. Reason: ac75z, iteration 2: with B's condition held at 900 (bclamp 30) Hildreth's step still left its box 2.13 times: when the
# linearised constraints cannot all be met inside the box, its coordinate ascent must balance elastic multipliers at their cap against the
# box rows' uncapped multipliers and does not get there in 50,000 sweeps (development notes, 11 Dec 03:25 Madrid). Default hildreth.
const QPSOLVER = get(kv, "qpsolver", "hildreth"); QPSOLVER in ("hildreth", "ipm") || error("qpsolver=hildreth | ipm")
const QPINFO = Ref((iters=0, res=0.0, dmax=0.0))
# clw, cpgroup, qpdump (opt-in, 12 Dec 2026, after ac75q iteration 1; see the header). Defaults: clw=1, cpgroup=0, no dump: unchanged.
const CLW = num("clw", 1.0); (isfinite(CLW) && CLW > 0) || error("clw must be a positive number")
const CPGROUP = num("cpgroup", 0) > 0
CPGROUP && !CPCELL && error("cpgroup=1 needs cpcell=1: it lets each point's per-wall-cell rows share one slack; without cpcell a point has one smooth-minimum row and nothing to group")
CPGROUP && QPSOLVER != "ipm" && error("cpgroup=1 needs qpsolver=ipm: the shared slack is a variable of the interior-point QP (qp_ipm's grp); Hildreth's dual ascent (qp) caps each row's multiplier on its own and has no shared cap")
const GPTS = CPGROUP ? [k for k in 1:K if NCP[k] > 0] : Int[]                # (cpgroup) the points whose wall-cell rows share a slack
const GRPR = [CPOFF[k]+1:CPOFF[k]+NCP[k] for k in GPTS]                     # (cpgroup) their rows
const OTHR = CPGROUP ? setdiff(NEQ+1:NCON, reduce(vcat, collect.(GRPR); init=Int[])) : Int[]   # (cpgroup) every other inequality row (own slack)
# (cpgroup) each inequality row's group for qp_ipm: 0 = its own slack, k = the slack of point k's wall-cell rows
const QPGRP = let gid = zeros(Int, CPGROUP ? NCON - NEQ : 0)
    for (k, r) in zip(GPTS, GRPR); gid[r .- NEQ] .= k; end
    gid
end
"""(cpgroup) The merit's violation with each bounded point's wall-cell rows taken as one row, its largest shortfall: sum |c_i| over the
equalities + sum_k max(0, max_i -c_i over point k's rows) + sum of max(0, -c_i) over the other inequality rows."""
violg(c) = sum(abs, c[1:NEQ]) + sum(max(0.0, -minimum(view(c, r))) for r in GRPR; init=0.0) + sum(max(0.0, -c[i]) for i in OTHR; init=0.0)
"(cpgroup) Each grouped point's violation in Cp units (bound - hard Cp_min; 0 when met), from the unscaled constraint values cu."
grpshort(cu) = [max(0.0, -minimum(view(cu, r))) for r in GRPR]
"(cpgroup) One line: each point's hard shortfall in Cp units and the merit's parts, from the unscaled (cu) and scaled (c) constraint values."
grpline(cu, c) = "(cpgroup) per-point hard shortfall (bound - hard Cp_min, Cp units, 0 when met): " * join([@sprintf("point %d %.5f", k, v) for (k, v) in zip(GPTS, grpshort(cu))], ", ") *
    @sprintf("; the merit's parts: lifts %.4e, other equalities %.4e, grouped wall-cell rows %.4e, other inequality rows %.4e", sum(abs, c[1:K]), sum(abs, c[K+1:NEQ]; init=0.0),
             sum(max(0.0, -minimum(view(c, r))) for r in GRPR; init=0.0), sum(max(0.0, -c[i]) for i in OTHR; init=0.0))
"""(clw, cpgroup) The QP's planned lift changes (its linear model A d, before any trim) against each point's lift error, from the scaled
values c (the trial QP: the constraints at z; the corrected QP: its model's constant, the values at the trial point minus A d)."""
plannedlifts(Ad, c, what) = "the " * what * " QP's planned lift changes (linear model, before any trim): " * join([(e = c[k] / CS[k]; p = Ad[k] / CS[k];
    @sprintf("point %d: C_L - C_L* %+.4e, planned %+.4e -> %+.4e (%s)", k, e, p, e + p, e == 0 ? "at target" : p * e < 0 ? "toward" : "AWAY")) for k in 1:K], "; ")
const LWDIAG = CLW != 1 || CPGROUP                                          # the planned lift changes printed after each QP
const QPDUMP = let p = get(kv, "qpdump", ""); isempty(p) ? "" : isabspath(p) ? p : joinpath(@__DIR__, p); end
const QPN = Ref(0); const QPCTX = Ref((it=0, trial=0, what=""))             # (qpdump) the instance counter; the iteration, trial and QP of the next instance
# gw, soctrim, csfrom (opt-in, 12 Dec 2026, ac75r Amendment 1; see the header). Defaults: gw=1, soctrim=0, no csfrom: unchanged.
const GW = num("gw", 1.0); (isfinite(GW) && GW > 0) || error("gw must be a positive number")
const SOCTRIM = num("soctrim", 0) > 0
SOCTRIM && !SOC && error("soctrim=1 needs soc=1: it trims the second-order-corrected step, which only soc=1 makes")
SOCTRIM && TRIM <= 0 && error("soctrim=1 needs trim > 0: it runs the trial's trim loop (up to trim pitch corrections per point) on the corrected step")
const CSFROM = let w = get(kv, "csfrom", "")
    isempty(w) ? "" : (p = split(w, ':'); (length(p) == 2 && !isempty(p[1]) && tryparse(Int, p[2]) !== nothing) || error("csfrom=<tag>:<iteration>");
                       joinpath(DESIGNS, p[1], @sprintf("iter_%02d.jls", parse(Int, p[2]))))
end
!isempty(CSFROM) && !CPGROUP && error("csfrom needs cpgroup=1: only a cpgroup=1 run writes its scales and s_k into its iteration files")
!isempty(CSFROM) && !haskey(kv, "resume") && error("csfrom needs resume=: it keeps a resumed run's scaling; a fresh run fixes its own")
!isempty(CSFROM) && !isfile(CSFROM) && error("csfrom: ", CSFROM, " does not exist")
"(cpgroup) The fields every iteration file of a cpgroup=1 run carries for csfrom (none without cpgroup): CS, s_k, the lowest cells, the grouping, clw, gw."
csextra() = CPGROUP ? (; cs=copy(CS), sk=copy(SGRP), skcell=copy(IGRP), grows=copy(GRPR), clw=CLW, gw=GW) : (;)
"""(csfrom) Restore CS, s_k (SGRP) and the lowest cells (IGRP) in place, bit for bit, from the iteration file at path, after checking that it
holds them with this run's row count, grouping, clw and gw. Returns the file's contents."""
function csrestore!(CS, SGRP, IGRP, path)
    R = deserialize(path)
    hasproperty(R, :cs) || error("csfrom: ", path, " holds no scales (it was not written by a cpgroup=1 run of this optimiser)")
    length(R.cs) == length(CS) || error("csfrom: ", path, " holds ", length(R.cs), " scales; this run has ", length(CS), " rows")
    (length(R.sk) == length(SGRP) && R.grows == GRPR) || error("csfrom: ", path, "'s grouped rows ", R.grows, " are not this run's ", GRPR)
    (R.clw == CLW && R.gw == GW) || error("csfrom: ", path, " was written with clw ", R.clw, " and gw ", R.gw, "; this run has clw ", CLW, " and gw ", GW)
    CS .= R.cs; SGRP .= R.sk; IGRP .= R.skcell
    R
end
"(gw) The R9 line of an accepted iteration: the leading-edge row (chord), the least station-thickness margin (chord), the smallest radius of curvature."
r9line(it, z, cu) = @sprintf("R9GEO iteration=%d le_row_chord=%s thickness_margin_chord=%s smallest_radius=%s rmin=%.6e", it,
    NLE > 0 ? @sprintf("%+.6e", cu[K+1]) : "none", NT > 0 ? @sprintf("%+.6e", minimum(cu[TROW+1:TROW+NT])) : "none",
    (SPLINE && RMIN > 0) ? @sprintf("%.6e", 1 / abs(kappa_max(spS(z))[2])) : "none", RMIN)
"""(soctrim) The trial's trim loop (the same statements as the trial's, in a function) on the states Ct, qt of the design zt, both changed in
place: each point's pitch corrected up to TRIM times until |C_L - C_L*| CS_k <= vtol. Returns whether every trimmed flow converged, the note
of a failed one, and the trial's per-point notes."""
function trimrun!(zt, Ct, qt)
    okt = true; notet = ""; tnote = String[]
    for k in 1:K
        local ip = NS + k; local sl = A[k, ip] / CS[k]; local ep = functionals(Ct[k], qt[k]).cl - CLT[k]; local nt = 0
        while abs(ep) * CS[k] > VTOL && nt < TRIM && sl != 0 && okt
            local dl = -ep / sl; ZOLD[] = copy(zt); zt[ip] += dl; local rs = flow!(zt, k, qt[k]); ZOLD[] = nothing; nt += 1
            rs[2] || (okt = false; notet = @sprintf("point %d: the trimmed flow did not converge (%d steps to %.1e)", k, rs[3], rs[4]); break)
            Ct[k] = rs[1]; local en = functionals(Ct[k], qt[k]).cl - CLT[k]
            abs(en - ep) > 1e-13 && (sl = (en - ep) / dl); ep = en
        end
        nt > 0 && push!(tnote, @sprintf("point %d: %d pitch corrections, lift error %+.1e", k, nt, ep))
    end
    okt, notet, tnote
end
"(qpdump) One QP instance and its solution, serialized to QPDUMP/qp_<nnnn>.jls."
function qp_dump(B, g, Kc, kk, neq, box, r)
    QPN[] += 1; mkpath(QPDUMP)
    serialize(joinpath(QPDUMP, @sprintf("qp_%04d.jls", QPN[])), (; n=QPN[], ctx=QPCTX[], tag, solver=QPSOLVER, cap=1e4, B=copy(B), g=copy(g), A=copy(Kc), rhs=copy(kk), NEQ=neq, box,
        cpgroup=CPGROUP, grp=copy(QPGRP), gpts=copy(GPTS), grows=copy(GRPR), clw=CLW, gw=GW, CS=copy(CS), K, NCP=copy(NCP), CPOFF=copy(CPOFF), d=copy(r[1]), lam=copy(r[2]), qpinfo=QPINFO[]))
end
"(cpgroup) The slack columns of qp_ipm's inequality rows: row j has its own slack when grp[j] == 0; the rows with the same grp[j] > 0 share one."
function grpslack(grp, ni)
    length(grp) == ni || error("cpgroup: the grouping has ", length(grp), " entries for ", ni, " inequality rows")
    col = zeros(Int, ni); seen = Dict{Int,Int}(); nc = 0
    for j in 1:ni
        if grp[j] == 0
            nc += 1; col[j] = nc
        else
            haskey(seen, grp[j]) || (nc += 1; seen[grp[j]] = nc); col[j] = seen[grp[j]]
        end
    end
    S = zeros(ni, nc); for j in 1:ni; S[j, col[j]] = 1.0; end
    S
end
"""(qpsolver=ipm) minimise g.d + 1/2 d.B d + cap (|E d - e|_1 + sum max(k - K d, 0)) over |d_i| <= box, E = the first neq rows of Kc, K the
rest: Hildreth's multiplier caps (equalities in [-cap, cap], inequalities in [0, cap]) written as the primal penalty they stand for, so both
solve one problem. Variables [d; p; q; t] with E d - p + q = e and K d + t >= k, p, q, t >= 0; Mehrotra's predictor-corrector on the dense
KKT system. Returns d (inside the box: an interior method never leaves it) and the multipliers of Kc's rows (the same signs as `qp`'s).
(cpgroup, 12 Dec 2026) With grp (one entry per inequality row, see grpslack) the rows of a group share one slack t_k, so the penalty of the
group is cap max(0, max_i (k_i - K_i d)); without it (default) every row has its own slack, as before."""
function qp_ipm(B, g, Kc, kk, neq, box; cap=1e4, iters=200, tol=1e-15, grp=nothing)   # to its floor: stops when 5 iterations bring no better residual
    nn = length(g); m = size(Kc, 1); ni = m - neq; Sg = grp === nothing ? Matrix(1.0I, ni, ni) : grpslack(grp, ni); nt = size(Sg, 2); ne = 2neq + nt; nx = nn + ne
    H = zeros(nx, nx); H[1:nn, 1:nn] .= Symmetric(B); cvec = vcat(g, fill(cap, ne))
    Aq = hcat(Kc[1:neq, :], -Matrix(1.0I, neq, neq), Matrix(1.0I, neq, neq), zeros(neq, nt)); bq = kk[1:neq]
    G = vcat(hcat(Kc[neq+1:m, :], zeros(ni, 2neq), Sg), hcat(-Matrix(1.0I, nn, nn), zeros(nn, ne)),
             hcat(Matrix(1.0I, nn, nn), zeros(nn, ne)), hcat(zeros(ne, nn), Matrix(1.0I, ne, ne)))
    hv = vcat(kk[neq+1:m], fill(-box, 2nn), zeros(ne)); mi = length(hv)
    x = zeros(nx); y = zeros(neq); s = ones(mi); zz = ones(mi)
    sd = 1 + norm(g, Inf) + opnorm(B, Inf); sp = 1 + box + norm(kk, Inf); se = 1 + cap   # the blocks' own scales (the cap's would hide d's)
    it = 0; res = Inf; start = true; best = (Inf, copy(x), copy(y), copy(zz), 0)   # the best iterate: the floor is about cap * eps; past it the scaling degenerates
    stepto(v, dv) = (a = 1.0; for i in eachindex(v); dv[i] < 0 && (a = min(a, -v[i] / dv[i])); end; a)
    while it < iters
        rd = H * x .+ cvec .- Aq' * y .- G' * zz; rp = Aq * x .- bq; ri = G * x .- s .- hv; mu = dot(s, zz) / mi
        res = max(norm(view(rd, 1:nn), Inf) / sd, norm(view(rd, nn+1:nx), Inf) / se, max(norm(rp, Inf), norm(ri, Inf)) / sp, mu / sd)   # complementarity on d's scale: the box rows carry small multipliers
        (!start && isfinite(res) && res < best[1]) && (best = (res, copy(x), copy(y), copy(zz), it))
        (!start && (res < tol || !isfinite(res) || it - best[5] >= 5)) && break
        W = zz ./ s; F = lu([H .+ G' * (W .* G) Aq'; Aq zeros(neq, neq)]; check=false)
        issuccess(F) || (F = lu([H .+ G' * (W .* G) .+ 1e-12 * I Aq'; Aq -1e-12 * I]))
        dir(rc) = (sol = F \ vcat(-rd .+ G' * ((rc .- zz .* ri) ./ s), -rp); dx = sol[1:nx]; ds = G * dx .+ ri; (dx, -sol[nx+1:end], ds, (rc .- zz .* ds) ./ s))
        dxa, dya, dsa, dza = dir(-s .* zz)
        if start   # Nocedal & Wright's starting point (QP, Sec. 16.6): the affine step from (0, 0, 1, 1); s, z = max(1, |s + ds|), max(1, |z + dz|)
            y .= dya; s .= max.(1.0, abs.(s .+ dsa)); zz .= max.(1.0, abs.(zz .+ dza)); start = false; continue
        end
        it += 1
        aa = min(stepto(s, dsa), stepto(zz, dza)); sig = (dot(s .+ aa .* dsa, zz .+ aa .* dza) / mi / mu)^3
        dx, dy, ds, dz = dir(-s .* zz .+ sig * mu .- dsa .* dza); a = min(1.0, 0.99 * min(stepto(s, ds), stepto(zz, dz)))
        if a < 0.5 * aa   # Mehrotra's corrector shortened the step: the centred direction without it
            dx, dy, ds, dz = dir(-s .* zz .+ sig * mu); a = min(1.0, 0.99 * min(stepto(s, ds), stepto(zz, dz)))
        end
        x .+= a .* dx; y .+= a .* dy; s .+= a .* ds; zz .+= a .* dz
    end
    res, x, y, zz, it = best; d = clamp.(x[1:nn], -box, box); QPINFO[] = (iters=it, res=res, dmax=maximum(abs, d) / box)
    d, vcat(y, zz[1:ni])
end
"""The QP by the chosen solver (qpsolver; default Hildreth's `qp`, unchanged); (cpgroup) qp_ipm with each grouped point's wall-cell rows
sharing one slack; (qpdump) the instance and its solution written."""
function qps(B, g, Kc, kk, neq, box)
    r = QPSOLVER == "ipm" ? (CPGROUP ? qp_ipm(B, g, Kc, kk, neq, box; grp=QPGRP) : qp_ipm(B, g, Kc, kk, neq, box)) : qp(B, g, Kc, kk, neq, box)
    isempty(QPDUMP) || qp_dump(B, g, Kc, kk, neq, box, r)
    r
end
"(qpsolver=ipm) the last QP's iterations and residual, reported with the trial."
qpnote(what) = (QPSOLVER == "ipm" && say(@sprintf("      (ipm) the %s QP: %d iterations, relative KKT residual %.1e, largest |d| %.3f of the box", what, QPINFO[].iters, QPINFO[].res, QPINFO[].dmax)); nothing)

# ---- the run ------------------------------------------------------------------------------------------------------------------------
"""(11 Dec 2026, review of the one-geometry fairing, finding 7) Refuse an iteration file `D` (resume or eval) whose design variables are not
this run's: another parametrisation (bumps, param=spline, splinefrom), other variable names (bump stations, control points), or in
splinefrom mode another definition (design knots, directions, free list, base knots, base control points; the base of an older file is
recovered from its stored curve as P - T (zc E)) or with param=spline another fitted design form. The variable count alone (the check
before) let z be read in another basis."""
function check_iterfile(D, what)
    mode = SPML ? "splinefrom" : SPLINE ? "param=spline" : "bumps"
    dmode = hasproperty(D, :design) ? "splinefrom" : hasproperty(D, :spline) ? "param=spline" : "bumps"
    dmode == mode || error(what, ": the iteration file is of ", dmode, ", this run of ", mode, " (same number of variables, another basis)")
    (hasproperty(D, :names) && collect(D.names) != vnames) && error(what, ": the iteration file's variables are not this run's: ", join(D.names, "; "), " against ", join(vnames, "; "))
    if SPML
        dd = D.design; ml = SPD.ml
        (collect(dd.Uc) == ml.Uc && Matrix(dd.E) == ml.E && collect(dd.free) == ml.free && collect(D.spline.U) == ml.Sf.U && size(D.spline.P) == size(ml.Sf.P)) ||
            error(what, ": the iteration file was made with another definition (", dd.definition, "; this run: ", SPFROM, ")")
        Pb = hasproperty(dd, :Pf) ? dd.Pf : D.spline.P .- ml.T * (dd.zc .* dd.E)
        maximum(abs, Pb .- ml.Sf.P) <= 1e-12 || error(what, @sprintf(": the iteration file's base curve differs from this definition's by %.2e chord in its control points", maximum(abs, Pb .- ml.Sf.P)))
    elseif SPLINE
        (D.spline.p == SPD.S.p && length(D.spline.U) == length(SPD.S.U) && maximum(abs, D.spline.U .- SPD.S.U) <= 1e-12 && size(D.spline.E) == size(SPD.S.E) &&
         maximum(abs, D.spline.E .- SPD.S.E) <= 1e-9 && collect(D.spline.free) == SPJ) || error(what, ": the iteration file's design form (knots, directions, free points) is not this run's")
    end
    nothing
end
z = zeros(n); qs = [copy(S.q) for S in SS]; it0 = 0
if haskey(kv, "resume")
    rtag, rit = split(kv["resume"], ':'); D = deserialize(joinpath(DESIGNS, rtag, @sprintf("iter_%02d.jls", parse(Int, rit)))); length(D.z) == n || error("the resumed design has another number of variables"); check_iterfile(D, "resume")
    z = copy(D.z); qs = [copy(q) for q in D.qs]; it0 = D.it; say("resumed from ", rtag, ", iteration ", rit)
    if TRANS && hasproperty(D, :trips)
        for k in 1:K; TRIPOF[qs[k]] = D.trips[k]; end
    end
end
TRANS && say(@sprintf("free transition (trans=en): Ncrit %.1f, loop tolerance %.0e chord, at most %d trip moves a flow, relaxation %.2f; baseline trips %s", NCRIT, ENTOL, ENPASS, ENRELAX,
    join([@sprintf("%.4f / %.4f", tripsof(k, qs[k])...) for k in 1:K], ", ") * (ENTMAX < 1.0 ? @sprintf("; trips held at or ahead of %.3f", ENTMAX) : "")))
# geocheck=<n>[:<amp>] (10 Dec 2026): no flow; the geometric rows (S1's leading edge, S2's maximum thickness and area, ...) at the start design and
# n - 1 random designs (the shape variables uniform in +-amp units, a fixed sequence): values, and analytic gradients against central differences
# of the same functions (step geoh units); the outlines, values and gradients in opt/<tag>/geocheck.jls; the run ends.
if haskey(kv, "geocheck")
    let gk = split(kv["geocheck"], ':'), ng = parse(Int, gk[1]), amp = length(gk) > 1 ? parse(Float64, gk[2]) : 2.0, hg = num("geoh", 1e-4), sv = Ref(UInt64(20261210)), recs = Any[]
        rnd() = (sv[] = sv[] * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Float64(sv[] >> 11) / 2.0^53)    # a fixed pseudo-random sequence
        gvals(zz) = vcat(lerow(zz), georows(zz)[1]); ggrad(zz) = vcat(legrad(zz), georows(zz)[2]); names = vcat(LENAMES, GNAMES)
        isempty(names) && (say("geocheck: no geometric rows (keys tmax, area, ...)"); close(logio); exit())
        say(@sprintf("geometry check: %d designs (the start and %d random, shape variables in +-%.2f units), central differences with step %.1e units", ng, ng - 1, amp, hg))
        for m in 1:ng
            zz = copy(z); m > 1 && (zz[1:NS] .= amp .* (2 .* [rnd() for _ in 1:NS] .- 1))
            (m > 1 && FLAPVAR) && (zz[NS+K+1:NS+2K] .= 10 .* amp .* (2 .* [rnd() for _ in 1:K] .- 1))   # (A2) the flaps too
            v0 = gvals(zz); G = ggrad(zz); FD = zeros(size(G))
            for i in 1:n
                zp = copy(zz); zp[i] += hg; zm = copy(zz); zm[i] -= hg; FD[:, i] = (gvals(zp) .- gvals(zm)) ./ (2hg)
            end
            xr, yr = outline(zz); tm = s2_tmax(xr, yr; grad=false); ar = s2_area(xr, yr; grad=false)[1]
            say(@sprintf("   design %d (largest shape variable %.3f units): maximum thickness %.10f at x/c %.4f, area %.12f", m, maximum(abs, zz[1:NS]; init=0.0), tm[1], tm[4], ar))
            for r in eachindex(names)
                e = norm(G[r, :] .- FD[r, :]) / max(norm(G[r, :]), 1e-300)
                say(@sprintf("      %s: value %+.10e, gradient norm %.6e, |analytic - central difference| / |analytic| = %.2e", names[r], v0[r], norm(G[r, :]), e))
            end
            push!(recs, (; z=zz, x=xr, y=yr, names, vals=v0, G, FD, tmax=tm[1], tmax_x=tm[4], area=ar))
        end
        serialize(joinpath(out, "geocheck.jls"), recs)
    end
    say("END ", tag, ": geometry check only"); close(logio); exit()
end
(pts_serial() && PARALLEL) && say("the linear solves keep a factorisation (lsolve=", LSOLVE[], "; one global record): the ", K, " points run in turn")
Cs, ok, note = flows!(z, qs); ok || error("the start states do not converge: " * note)
if SPLINE
    say(@sprintf("=== %s: %d points on %d x %d cells, %d variables (%d control points, %d pitches%s); thickness at x/c %s >= %s; sharpness of the smooth minimum %.0f",
        tag, K, GG[1].NI, GG[1].NJ, n, NS, K, FLAPVAR ? @sprintf(", %d flaps", K) : "", string(tst), string(round.(TB; digits=5)), KS_BETA[]))
else
    say(@sprintf("=== %s: %d points on %d x %d cells, %d variables (%d upper bumps, %d lower, %d pitches); thickness at x/c %s >= %s; sharpness of the smooth minimum %.0f",
        tag, K, GG[1].NI, GG[1].NJ, n, length(xu), length(xl), K, string(tst), string(round.(TB; digits=5)), KS_BETA[]))
end
NG > 0 && say("   geometric rows: ", join(GNAMES, ", "), "; at the start: ", geoline(z), isfinite(TMX0[1]) ? @sprintf(" (the baseline's maximum thickness %.6f at x/c %.4f)", TMX0...) : "")
FLAP && say(@sprintf("   flap: hinge at x/c %.4f, y %+.5f (the baseline's camber line), blended over +-%.3f chord, the wake cut following the trailing edge over %.2f chord; ", HINGE..., FBLEND, FWAKE),
    FLAPVAR ? @sprintf("one variable per point (%.0e rad per unit), |deflection| <= %.2f deg", SFLAP, rad2deg(FDMAX)) : "fixed deflections " * join([@sprintf("%+.3f", rad2deg(d)) for d in FLAPFIX], ", ") * " deg (not variables)")
VGRAD && say(@sprintf("   vgrad: the gradients with the far field's vortex following the lift (G = 0.5 U C_L, relaxation %.2f in the flows): the frozen-vortex rows corrected per point", VORTEX[]))
(num("vgrad", 0) > 0 && !VGRAD) && say("   vgrad: the baselines carry no far-field vortex (vortex=0): the gradients are the usual ones")
for k in 1:K
    say(@sprintf("   point %d (%s): incidence %.3f deg, Reynolds number %.3g, weight %.3f; C_L* %.5f (baseline %.5f); %s Cp_min %s (baseline smooth %.4f, hard %.4f); baseline C_D %.7f",
        k, srcs[k], PP[k].alpha_deg, PP[k].Re, wts[k], CLT[k], FB[k].cl, CPCELL ? "every wall cell's" : "smooth", isnan(CPB[k]) ? "free" : @sprintf(">= %.4f", CPB[k]), FB[k].cpmin, FB[k].cpmin_hard, FB[k].cd))
    WET[k] || say(@sprintf("      cavitating, sigma %.3f: baseline vapour volume %.4e; its weight in the objective %.3f; vapour volume %s", PP[k].sigma, FB[k].vapour, VWT[k], isnan(VB[k]) ? "free" : @sprintf("<= %.4e", VB[k])))
end
line(Fs, z) = join([@sprintf("point %d: C_D %.7f (%+.3f %%) C_L %.6f Cp_min %.4f (hard %.4f%s)%s pitch %+.4f deg", k, Fs[k].cd, 100 * (Fs[k].cd - FB[k].cd) / FB[k].cd, Fs[k].cl, Fs[k].cpmin, Fs[k].cpmin_hard,
        isnan(CPB[k]) ? "" : @sprintf("; bound %.4f", CPB[k]), WET[k] ? "" : @sprintf(" vapour %.4e (%+.2f %%%s)", Fs[k].vapour, 100 * (Fs[k].vapour / FB[k].vapour - 1), isnan(VB[k]) ? "" : @sprintf("; bound %.4e", VB[k])),
        rad2deg(z[NS+k] * scale[NS+k])) * (FLAP ? @sprintf(" flap %+.4f deg", rad2deg(flapang(z, k))) : "") for k in 1:K], " | ")
Fs, f, cu = evaluate(z, Cs, qs)
say(@sprintf("start (iteration %d): weighted drag %.7f (%+.3f %% of the baseline)  %s  thickness %s  (flow: %s)", it0, f, 100 * (f - f0) / f0, line(Fs, z), string(round.(thickness(z); digits=5)), note))
NG > 0 && say("   ", geoline(z))
# eval=<run tag>:<iteration> (26 Nov 2026): no optimisation; the design of that iteration of another run (the same variables) is computed on THESE
# baselines, e.g. a design made with the stand-in liquid on the real-water baseline, and the run ends. With morph=n the flow
# follows the shape from the baseline's to the design's; the states are saved as opt/<tag>/state_<k>.jls.
if haskey(kv, "eval")
    etag, eit = split(kv["eval"], ':'); De = deserialize(joinpath(DESIGNS, etag, @sprintf("iter_%02d.jls", parse(Int, eit))))
    length(De.z) == n || error("the design to evaluate has another number of variables"); check_iterfile(De, "eval")
    ze = copy(De.z); qe = [copy(q) for q in qs]; ZOLD[] = copy(z); Ce, oke, notee = flows!(ze, qe); ZOLD[] = nothing
    Fe, fe, ceu = evaluate(ze, Ce, qe)
    say(@sprintf("design of %s, iteration %s, on these baselines%s: weighted drag %.7f (%+.3f %% of the baseline)  %s  thickness %s  (flow: %s; %d shapes)", etag, eit, oke ? "" : " (NOT CONVERGED)",
        fe, 100 * (fe - f0) / f0, line(Fe, ze), string(round.(thickness(ze); digits=5)), notee, MORPHN[]))
    for k in 1:K
        local L = loads(Ce[k], qe[k]); serialize(joinpath(out, "state_$k.jls"), (; q=qe[k], par=PP[k], X=Ce[k].G.X, Y=Ce[k].G.Y, NIW=GG[k].NIW, NIF=GG[k].NIF, kind=GG[k].kind, loads=L, hist=Float64[],
            args=vcat([tag * "_$k"], runargs(k), WET[k] ? ["wet=1"] : String[], tripargs(k, qe[k]))))
    end
    say("END ", tag, ": evaluation only"); close(logio); exit()
end
# gradscan=<h1,h2,...> (8 Dec 2026): no optimisation; the gradients at this design (the start or the resumed one) for several steps of the mesh
# derivative (gradh's unit), each compared with the LAST one of the list; the gradients are kept in opt/<tag>/gradscan.jls and the run ends.
function gradscan(hs)
    Gs = [gradients(z, Cs, qs; h=hh) for hh in hs]; g0, A0 = Gs[end][1], Gs[end][2]
    rown(r) = r <= K ? "C_L of point $r" : r <= NEQ ? LENAMES[r - K] : r <= NEQ + sum(NCP) ? "pressure row $(r - NEQ)" : "vapour row $(r - NEQ - sum(NCP))"
    say(@sprintf("gradient scan: %d variables; one unit of a bump %.0e chord, of a pitch %.0e rad; reference step %.0e (the last of the list)", n, sb, sp, hs[end]))
    for (hh, G) in zip(hs, Gs)
        gg, AA = G[1], G[2]; dg = gg .- g0; i = argmax(abs.(dg))
        say(@sprintf("   step %.0e: weighted drag: norm %.6e, difference %.3e of the reference's norm, cosine 1 - %.2e, largest at %s (%+.5e against %+.5e)",
            hh, norm(gg), norm(dg) / norm(g0), 1 - dot(gg, g0) / (norm(gg) * norm(g0)), vnames[i], gg[i], g0[i]))
        worst = 0.0; wr = 0
        for r in 1:TROW
            nr = norm(A0[r, :]); nr > 1e-12 * max(1.0, maximum(norm, eachrow(A0))) || continue; e = norm(AA[r, :] .- A0[r, :]) / nr
            r <= K && (j = argmax(abs.(AA[r, :] .- A0[r, :])); say(@sprintf("      %s: norm %.6e, difference %.3e of the reference's norm, largest at %s (%+.5e against %+.5e)", rown(r), norm(AA[r, :]), e, vnames[j], AA[r, j], A0[r, j])))
            r > K && e > worst && ((worst, wr) = (e, r))
        end
        TROW > K && say(@sprintf("      the other %d rows together: difference %.3e of the reference's norm; the worst row (%s) %.3e of its own", TROW - K, norm(AA[K+1:TROW, :] .- A0[K+1:TROW, :]) / norm(A0[K+1:TROW, :]), wr == 0 ? "none" : rown(wr), worst))
    end
    serialize(joinpath(out, "gradscan.jls"), (; hs, gs=[G[1] for G in Gs], As=[G[2] for G in Gs], names=vnames, z, sbump=sb, spitch=sp))
end
if haskey(kv, "gradscan")
    gradscan(parse.(Float64, split(kv["gradscan"], ','))); say("END ", tag, ": gradient scan only"); close(logio); exit()
end
# fdcheck=<i>:<d>[,<i>:<d>...] (8 Dec 2026): no optimisation; for variable number i the flows are converged again at z + d and z - d (scaled
# units, from this design's states, as a trial's flows are) and the central differences of the weighted drag and of each point's lift are set
# against the gradients' entries. Use a tight ctol / tol: the difference of two flows carries their convergence error over 2 d.
# fdchord=1 (PROPOSAL, 11 Dec 2026, validation/ac75_draggrad_20261211; default 0 = unchanged): with every point wetted and no free transition,
# the flows at z +- d are converged again from this design's states by a chord Newton on each state's own exact Jacobian (factorised once),
# with the far field's vortex at its fixed point (G = 0.5 U C_L before every residual: no relaxation lag), to the residual's roundoff floor.
# Why: the flows' response to the design variables is not smooth at scales below about 1e-3 units (review 11 Dec, A3); at point 3 of the AC75 chain the
# central differences at steps 0.05 and 0.2 differ from the derivative by up to 2.2 % (NOSE) and 0.7 % (PITCH), and their Richardson
# extrapolation is not valid; differences at steps 1e-4 to 1e-5 agree to 0.002 %. Small steps need flows converged to the floor and the
# vortex at its fixed point (newton!'s 0.3 relaxation can leave a lag its residual test does not see). With three or more steps of one
# variable, the plateau of the three smallest is printed at the end (drag, each point's C_L, each bounded point's Cp_min row), only with
# fdchord=1. fdtol=<r> (default 3e-12, point 3's floor was 5.6e-13) is the chord's residual tolerance. With fdchord=1 the one-sided lines use
# the base converged again by the same chord iteration. fdchord=1 at a cavitating point or with free transition is an error (review B3).
const FDCHORD = num("fdchord", 0) > 0
const FDTOL = num("fdtol", 3e-12)
function fd_chord!(zt, qt, Fk; tol=FDTOL, maxit=40)
    Ct = Any[]; ok = true; notes = String[]; rows = [1, 2, 3, 5, 6]
    for k in 1:K
        C = on_mesh(CC0[k], mesh(zt, k)); q = qt[k]; qv = vec(q); keep = KEEPK[k]; ref = reference(C)
        F = Fk[k]; rprev = Inf; nslow = 0; nfac = 0; Lp = (cl=NaN, cd=NaN); rn = Inf; nit = 0; conv = false
        while nit < maxit
            nit += 1
            VORTEX[] > 0 && (VORTEX_G[] = 0.5 * C.P.U * loads(C, q).cl)
            R = residual(C, q); rn = maximum(norms(C, R)[rows] ./ ref[rows]); L = loads(C, q)
            (rn < tol && abs(L.cd - Lp.cd) < 3e-15 && abs(L.cl - Lp.cl) < 3e-14) && (conv = true; break)
            (rn > 0.5 * rprev && rn > 1e-10) ? (nslow += 1) : (nslow = 0)
            nslow >= 2 && (F = direct_lu(jacobian(C, q)[keep, keep]); nfac += 1; nslow = 0)
            qv[keep] .-= F \ vec(R)[keep]; rprev = rn; Lp = L
        end
        VORTEX[] > 0 && (VGOF[q] = VORTEX_G[])
        ok &= conv; push!(Ct, C)   # (review B4) converged only when the stop test held, not when maxit ends with rn below tol
        why = conv ? "" : rn < tol ? " (NOT CONVERGED: maxit with the loads still changing)" : " (NOT CONVERGED: residual above fdtol at maxit)"
        push!(notes, @sprintf("point %d: chord, %d iterations to %.1e%s%s", k, nit, rn, nfac > 0 ? @sprintf(", %d refactorisations", nfac) : "", why))
    end
    Ct, ok, join(notes, "; ")
end
function fdcheck(list)
    gf, A, = gradients(z, Cs, qs); _, fb, cb = evaluate(z, Cs, qs)   # cb: the constraint values at the state (rows as A's)
    usechord = FDCHORD && all(WET) && !TRANS
    FDCHORD && !usechord && error("fdchord=1 is for wetted points without free transition (review B3: newton! flows at steps of 1e-4 are not a reference)")
    Fk = usechord ? [(vg_restore!(qs[k]); direct_lu(jacobian(Cs[k], qs[k])[KEEPK[k], KEEPK[k]])) for k in 1:K] : nothing
    fb1, cb1 = fb, cb                                                # (review B9) with fdchord, the one-sided lines use the chord-converged base
    if usechord
        qb = [copy(q) for q in qs]; Cb, okb, noteb = fd_chord!(copy(z), qb, Fk); _, fb1, cb1 = evaluate(copy(z), Cb, qb)
        say("   fdchord base for the one-sided lines: ", noteb)
        for k in 1:K; vg_restore!(qs[k]); end
    end
    cpr = [(k, CPCELL ? CPOFF[k] + argmin(cb[CPOFF[k]+1:CPOFF[k]+NCP[k]]) : CPOFF[k] + 1) for k in BND if NCP[k] > 0]   # (review B2) rows as printed per step
    table = Dict{Int,Vector{Any}}()
    for item in list
        i = parse(Int, split(item, ':')[1]); d = parse(Float64, split(item, ':')[2]); vals = Any[]
        for sgn in (1, -1)
            zt = copy(z); zt[i] += sgn * d; qt = [copy(q) for q in qs]
            if usechord
                Ct, okt, notet = fd_chord!(zt, qt, Fk)
            else
                ZOLD[] = copy(z); Ct, okt, notet = flows!(zt, qt); ZOLD[] = nothing
            end
            Ft, ft, ct = evaluate(zt, Ct, qt); push!(vals, (ft, ct, okt, notet))
        end
        fd = (vals[1][1] - vals[2][1]) / (2d)
        usechord && push!(get!(table, i, Any[]), (d, fd, [(vals[1][2][k] - vals[2][2][k]) / (2d) for k in 1:K],
                                                  [(vals[1][2][r] - vals[2][2][r]) / (2d) for (_, r) in cpr]))   # (review B1, B2)
        say(@sprintf("   %s (variable %d), step %.1e: weighted drag: difference of two flows %+.6e, gradient %+.6e, ratio %.5f%s", vnames[i], i, d, fd, gf[i], gf[i] / fd, (vals[1][3] && vals[2][3]) ? "" : " (A FLOW DID NOT CONVERGE)"))
        for k in 1:K
            fl = (vals[1][2][k] - vals[2][2][k]) / (2d); say(@sprintf("      C_L of point %d: difference of two flows %+.6e, gradient %+.6e, ratio %.5f", k, fl, A[k, i], A[k, i] / fl))
        end
        # (11 Dec 2026, second review W1.9 consequence (b)) the suction-peak constraint rows, as the optimiser uses them: with cpcell=0 one
        # row per bounded point (the smooth minimum, cpmin - bound); with cpcell=1 the row of the cell that is lowest at the state
        for k in BND
            NCP[k] == 0 && continue
            r = CPCELL ? CPOFF[k] + argmin(cb[CPOFF[k]+1:CPOFF[k]+NCP[k]]) : CPOFF[k] + 1
            fc = (vals[1][2][r] - vals[2][2][r]) / (2d)
            say(@sprintf("      Cp_min of point %d (%s, constraint row %d, value %+.6e at the state): difference of two flows %+.6e, gradient %+.6e, ratio %.5f",
                k, CPCELL ? "the lowest cell's row" : "smooth minimum", r, cb[r], fc, A[r, i], A[r, i] / fc))
        end
        say("      flows: ", vals[1][4], " | ", vals[2][4])
        say(@sprintf("      one-sided: weighted drag %.9e at the state, %+.6e per unit towards +, %+.6e towards -; C_L of point 1 %+.6e towards +, %+.6e towards - (values %.9f, %.9f, %.9f)",
            fb1, (vals[1][1] - fb1) / d, (fb1 - vals[2][1]) / d, (vals[1][2][1] - cb1[1]) / d, (cb1[1] - vals[2][2][1]) / d, vals[2][2][1] + CLT[1], cb1[1] + CLT[1], vals[1][2][1] + CLT[1]))
    end
    for i in sort(collect(keys(table)))                               # (fdchord proposal) the plateau of the three smallest steps of a variable
        length(table[i]) >= 3 || continue
        s = sort(table[i]; by=first)[1:3]; ds = [r[2] for r in s]; m = sum(ds) / 3
        say(@sprintf("   %s (variable %d): plateau of the steps %s: weighted drag %+.7e, spread %.4f %%, gradient / plateau %.6f",
            vnames[i], i, join([@sprintf("%.0e", r[1]) for r in s], ", "), m, 100 * (maximum(ds) - minimum(ds)) / abs(m), gf[i] / m))
        for k in 1:K
            ls = [r[3][k] for r in s]; ml = sum(ls) / 3
            say(@sprintf("      C_L of point %d: plateau %+.7e, spread %.4f %%, gradient / plateau %.6f", k, ml, 100 * (maximum(ls) - minimum(ls)) / abs(ml), A[k, i] / ml))
        end
        for (m, (k, r)) in enumerate(cpr)                               # (review B2) the suction-peak rows
            cs = [x[4][m] for x in s]; mc = sum(cs) / 3
            say(@sprintf("      Cp_min of point %d (constraint row %d): plateau %+.7e, spread %.4f %%, gradient / plateau %.6f",
                k, r, mc, 100 * (maximum(cs) - minimum(cs)) / abs(mc), A[r, i] / mc))
        end
    end
end
"""tancheck=<i>,<i>,... (8 Dec 2026, a diagnostic after chain_fdcheck's miss): for each cavitating point and each listed variable, the
derivatives of the lift, the drag, the vapour volume and the weighted drag along +e_i and along -e_i, (a) with the plain tangent
J x = -dR/dz_i (what the gradients hold; the residual's slope at a cell exactly on a composition bound is the inner side's) and
(b) with the composition's bounds as an active set, as the flows' Newton steps hold them (cav_lin.jl: abound): a cell on a bound
whose tangent points out of [0, 1] keeps its composition (its vapour row replaced by "no change"), rounds until none joins. The
central difference of two re-converged flows compares with (D+ - D-) / 2 of (b)."""
function tancheck(list)
    for k in 1:K
        WET[k] && continue
        C = Cs[k]; q = qs[k]; G = C.G; vg_restore!(q); J = jacobian(C, q); g = functional_gradients(C, q); F = direct_lu(J); a = vec(q[4, :, :]); nc = length(a)
        on0 = findall(x -> x <= 1e-12, a); on1 = findall(x -> x >= 1 - 1e-12, a)
        say(@sprintf("   point %d: %d cells, composition exactly on 0 in %d, on 1 in %d, strictly inside in %d (below 1e-6: %d; above 1 - 1e-6: %d)", k, nc, length(on0), length(on1),
            nc - length(on0) - length(on1), count(x -> 1e-12 < x < 1e-6, a), count(x -> 1 - 1e-6 < x < 1 - 1e-12, a)))
        wv = VWT[k] * FB[k].cd / FB[k].vapour
        for item in list
            i = parse(Int, item); h = GRADH; zp = copy(z); zp[i] += h; zm = copy(z); zm[i] -= h
            Cp = on_mesh(CC0[k], mesh(zp, k)); Rp = residual(Cp, q); Fp = functionals(Cp, q); Cm = on_mesh(CC0[k], mesh(zm, k)); Rm = residual(Cm, q); Fm = functionals(Cm, q)
            dR = vec(Rp .- Rm) ./ (2h); mcl = (Fp.cl - Fm.cl) / (2h); mcd = (Fp.cd - Fm.cd) / (2h); mv = (Fp.vapour - Fm.vapour) / (2h)
            say(@sprintf("   %s (variable %d): mesh parts at fixed flow: C_L %+.6e, C_D %+.6e, vapour %+.6e", vnames[i], i, mcl, mcd, mv))
            res = Dict{Tuple{Int,Symbol},NTuple{4,Float64}}()
            for s in (1, -1)
                der(x) = (cl = s * mcl + dot(g.cl, x); cd = s * mcd + dot(g.cd, x); v = s * mv + dot(g.vapour, x); (cl, cd, v, wts[k] * cd + wv * v))
                x = F \ (-s .* dR); res[(s, :plain)] = der(x); held = falses(nc); rounds = 0; xa = x; out0 = 0; out1 = 0
                for r in 1:12
                    X4 = xa[4:NQ:end]; tolx = 1e-10 * maximum(abs, X4); nadd = 0
                    for c in on0; (!held[c] && X4[c] < -tolx) && (held[c] = true; nadd += 1; out0 += 1); end
                    for c in on1; (!held[c] && X4[c] > tolx) && (held[c] = true; nadd += 1; out1 += 1); end
                    nadd == 0 && break
                    rounds = r; A2 = copy(J); rv = rowvals(A2); nz = nonzeros(A2)
                    @inbounds for kk in eachindex(rv)
                        rw = rv[kk]; (rw % NQ == 4 && held[(rw - 1) ÷ NQ + 1]) && (nz[kk] = 0.0)
                    end
                    rhs = -s .* dR
                    for c in 1:nc; held[c] && (A2[NQ * (c - 1) + 4, NQ * (c - 1) + 4] = 1.0; rhs[NQ * (c - 1) + 4] = 0.0); end
                    xa = direct_lu(A2) \ rhs
                end
                res[(s, :held)] = der(xa); hc = findall(held)
                hrows = [NQ * (c - 1) + 4 for c in hc]; miss = isempty(hrows) ? 0.0 : norm(J[hrows, :] * xa .+ s .* dR[hrows]); allv = norm((J * x)[4:NQ:end])
                xs = [G.xc[(c - 1) % G.NI + 1, (c - 1) ÷ G.NI + 1] for c in hc]; js = [(c - 1) ÷ G.NI + 1 for c in hc]
                X4 = x[4:NQ:end]; big = isempty(hc) ? 0.0 : maximum(abs, X4[hc]); inside = [c for c in 1:nc if 1e-12 < a[c] < 1 - 1e-12]
                say(@sprintf("      along %se: plain tangent C_L %+.6e, C_D %+.6e, vapour %+.6e, weighted drag %+.6e", s > 0 ? "+" : "-", res[(s, :plain)]...))
                say(@sprintf("         bounds held: %d cells (%d on 0, %d on 1; %d rounds; x/c %.4f to %.4f, rows %d to %d; the plain tangent's largest outward composition change among them %.3e per unit, largest change among the cells strictly inside %.3e): C_L %+.6e, C_D %+.6e, vapour %+.6e, weighted drag %+.6e",
                    length(hc), out0, out1, rounds, isempty(xs) ? NaN : minimum(xs), isempty(xs) ? NaN : maximum(xs), isempty(js) ? 0 : minimum(js), isempty(js) ? 0 : maximum(js), big, isempty(inside) ? 0.0 : maximum(abs, X4[inside]), res[(s, :held)]...))
                say(@sprintf("         the held cells' vapour rows, linearised residual left unmet: norm %.3e (the plain tangent's vapour rows' product, all cells: %.3e)", miss, allv))
                if haskey(kv, "tanscan")                                   # the residual of the state moved along each tangent, on the mesh moved with it: the right tangent's falls as e squared
                    ref = reference(C); rows = collect(1:NQ)
                    for e in parse.(Float64, split(kv["tanscan"], ','))
                        ze = copy(z); ze[i] += s * e; Ce = on_mesh(CC0[k], mesh(ze, k)); nr = Float64[]
                        for v in (zero(x), x, xa)
                            qe = q .+ e .* reshape(v, size(q)); @views qe[4, :, :] .= clamp.(qe[4, :, :], 0.0, 1.0)
                            push!(nr, all(>(0), view(qe, 1, :, :)) ? maximum(norms(Ce, residual(Ce, qe))[rows] ./ ref[rows]) : NaN)
                        end
                        say(@sprintf("         step %.1e along %se: residual of the unmoved state %.3e, moved along the plain tangent %.3e, along the tangent with bounds held %.3e", e, s > 0 ? "+" : "-", nr...))
                    end
                end
            end
            for (lab, key) in (("plain tangent", :plain), ("bounds held", :held))
                p = res[(1, key)]; m = res[(-1, key)]
                say(@sprintf("      %s, (D+ - D-) / 2: C_L %+.6e, C_D %+.6e, vapour %+.6e, weighted drag %+.6e; one-sided asymmetry (D+ + D-) of C_L %+.3e", lab, ((p .- m) ./ 2)..., p[1] + m[1]))
            end
        end
    end
end
if haskey(kv, "tancheck")
    tancheck(split(kv["tancheck"], ',')); say("END ", tag, ": tangent check only"); close(logio); exit()
end
"""zsweep=<i>:<step>:<n> (8 Dec 2026, a diagnostic): the response along one variable. From the design z, n flows at z + m step e_i
(m = 1..n; step may be negative), each continued from the one before (the flows' own march), and at the start and at each of them
the functionals and the tangent's derivatives of the lift, the drag, the vapour volume and the weighted drag with respect to
that variable (one factorisation and one solve per state). One cavitating point (the first). Written to opt/<tag>/zsweep.jls."""
function zsweep(item)
    t = split(item, ':'); i = parse(Int, t[1]); st = parse(Float64, t[2]); nn = parse(Int, t[3]); k = 1; wv = VWT[k] * FB[k].cd / FB[k].vapour; rows = Any[]
    ivs = vcat(i, haskey(kv, "zvars") ? parse.(Int, split(kv["zvars"], ',')) : Int[])        # zvars=<j,...>: the slopes with respect to these variables too, at every point
    slopes(zt, C, q) = begin
        J = jacobian(C, q); g = functional_gradients(C, q); h = GRADH; Fl = direct_lu(J); res = NTuple{4,Float64}[]
        for iv in ivs
            zp = copy(zt); zp[iv] += h; zm = copy(zt); zm[iv] -= h
            Cp = on_mesh(CC0[k], mesh(zp, k)); Rp = residual(Cp, q); Fp = functionals(Cp, q); Cm = on_mesh(CC0[k], mesh(zm, k)); Rm = residual(Cm, q); Fm = functionals(Cm, q)
            x = Fl \ (-vec(Rp .- Rm) ./ (2h)); cl = (Fp.cl - Fm.cl) / (2h) + dot(g.cl, x); cd = (Fp.cd - Fm.cd) / (2h) + dot(g.cd, x); v = (Fp.vapour - Fm.vapour) / (2h) + dot(g.vapour, x)
            push!(res, (cl, cd, v, wts[k] * cd + wv * v))
        end
        res
    end
    report(m, zt, C, q, F, fv, ok, note) = begin
        S = slopes(zt, C, q); s = S[1]; push!(rows, (; m, off=m * st, f=fv, cl=F.cl, cd=F.cd, vapour=F.vapour, dcl=s[1], dcd=s[2], dv=s[3], df=s[4], ok, vars=ivs, slopes=S))
        say(@sprintf("   offset %+.5f: weighted drag %.9e, C_L %.9f, C_D %.9f, vapour %.6e; slopes with respect to the variable: weighted drag %+.6e, C_L %+.6e, C_D %+.6e, vapour %+.6e%s  (%s)",
            m * st, fv, F.cl, F.cd, F.vapour, s[4], s[1], s[2], s[3], ok ? "" : " (THE FLOW DID NOT CONVERGE)", note))
        for (n2, iv) in enumerate(ivs)
            n2 == 1 && continue
            say(@sprintf("      at offset %+.5f, slopes with respect to %s (variable %d): weighted drag %+.6e, C_L %+.6e, C_D %+.6e, vapour %+.6e", m * st, vnames[iv], iv, S[n2][4], S[n2][1], S[n2][2], S[n2][3]))
        end
        serialize(joinpath(out, "zsweep.jls"), (; variable=i, name=vnames[i], step=st, rows, z))
    end
    say("   sweep of ", vnames[i], " (variable ", i, "), step ", st, ", ", nn, " flows")
    F0, f0v, _ = evaluate(z, Cs, qs); report(0, z, Cs[k], qs[k], F0[k], f0v, true, "the start")
    zc = copy(z); qc = [copy(q) for q in qs]
    for m in 1:nn
        zt = copy(z); zt[i] += m * st; ZOLD[] = copy(zc); Ct, okt, notet = flows!(zt, qc); ZOLD[] = nothing
        Ft, ft, _ = evaluate(zt, Ct, qc); report(m, zt, Ct[k], qc[k], Ft[k], ft, okt, notet); zc = zt
        okt || (say("   sweep stopped: a flow did not converge"); break)
    end
end
if haskey(kv, "zsweep")
    zsweep(kv["zsweep"]); say("END ", tag, ": sweep only"); close(logio); exit()
end
if haskey(kv, "fdcheck")
    fdcheck(split(kv["fdcheck"], ',')); say("END ", tag, ": gradient check only"); close(logio); exit()
end
g, Au, ta, tg, preds = gradients(z, Cs, qs); g ./= f0
const CS = 1 ./ [max(norm(Au[i, :]), 1e-12) for i in axes(Au, 1)]           # the constraints' scales: fixed, from the first gradients
# (clw, cpgroup; 12 Dec 2026) the scales changed here, where they are fixed, so a resumed run changes them at its own first gradients too:
# the lift rows times clw; every wall-cell row of a grouped point at s_k, the scale of the point's lowest wall cell at this state
CLW != 1 && (CS[1:K] .*= CLW)
GW != 1 && (CS[K+1:NEQ] .*= GW; CS[TROW+1:NCON] .*= GW)                    # (gw) the leading-edge, thickness and geometric rows; not the wall-cell and vapour rows
const CS1 = CPGROUP ? copy(CS) : Float64[]                                 # (cpgroup) the per-cell scales before the grouping (reported)
const SGRP = zeros(length(GPTS)); const IGRP = zeros(Int, length(GPTS))    # (cpgroup) s_k and the lowest wall cell of each grouped point
for (m, r) in enumerate(GRPR)
    local il = r[argmin(cu[r])]; SGRP[m] = CS[il]; IGRP[m] = il - first(r) + 1; CS[r] .= SGRP[m]
end
const CSREC = isempty(CSFROM) ? nothing : let CSNEW = copy(CS), R = csrestore!(CS, SGRP, IGRP, CSFROM)   # (csfrom) after the fixing above, for the comparison
    say(@sprintf("   csfrom: the scales and s_k restored from %s (iteration %d of %s); against the ones fixed at this start: largest relative difference %.3e; s_k %s",
        CSFROM, R.it, basename(dirname(CSFROM)), maximum(abs.(CS .- CSNEW) ./ CSNEW), join([@sprintf("%.6g (here %.6g)", s, CSNEW[first(r)]) for (s, r) in zip(SGRP, GRPR)], ", ")))
    R
end
A = CS .* Au; c = CS .* cu; viol(c) = CPGROUP ? violg(c) : sum(abs, c[1:NEQ]) + sum(max(0.0, -ci) for ci in c[NEQ+1:end])
say(@sprintf("   gradients: %.0f s (the factorisations and solves %.0f s); constraint scales (1 / gradient norm): C_L %s, Cp_min %s, vapour %s, thickness %s%s%s", tg, ta,
    string(round.(CS[1:K]; digits=2)), CPCELL ? @sprintf("per wall cell, %.2g to %.2g", extrema(CS[NEQ+1:NEQ+sum(NCP)])...) : string(round.(CS[NEQ+1:NEQ+sum(NCP)]; digits=2)), string(round.(CS[NEQ+sum(NCP)+1:TROW]; sigdigits=3)), string(round.(CS[TROW+1:TROW+NT]; digits=1)),
    CLW != 1 ? @sprintf("; the C_L scales include the lift rows' weight clw = %g", CLW) : "",
    GW != 1 ? @sprintf("; the leading-edge, thickness and geometric rows' scales include their weight gw = %g", GW) : ""))
NLE + NG > 0 && say("      scales of the geometric rows: ", join([@sprintf("%s %.3g", nm, s) for (nm, s) in zip(vcat(LENAMES, GNAMES), vcat(CS[K+1:NEQ], CS[TROW+NT+1:NCON]))], ", "))
CPGROUP && say("      (cpgroup) each point's wall-cell rows share one elastic slack and one scale s_k = 1 / |gradient of its lowest wall cell| (the per-cell scales were ",
    @sprintf("%.3g to %.3g", extrema(CS1[NEQ+1:NEQ+sum(NCP)])...), "): ", join([@sprintf("point %d: s_k %.6g (cell %d of %d, x/c %.5f, hard Cp_min %.5f, bound %.4f)", k, SGRP[m], IGRP[m], NCP[k],
    Cs[k].G.xc[GG[k].NIW+IGRP[m], 1], cu[GRPR[m][IGRP[m]]] + CPB[k], CPB[k]) for (m, k) in enumerate(GPTS)], "; "))
CPGROUP && say("      at the start: ", grpline(cu, c))
box = num("box", 0.25); mu = 0.0; boxmax = num("boxmax", 8.0)       # boxmax: the cap of the box's growth (8, the first form's; boxlearn lowers it)
# bclamp (opt-in, 11 Dec 2026, lead): the damped-BFGS matrix B with its eigenvalues held in [b0 / f, b0 f], b0 = |g| / box at this run's
# start (the initial scaling), after every update and on a resumed start. Reason: ac75x, iteration 1 -> 2: one update took B from 0.025 I
# to eigenvalues 7.7e-3 .. 534 (condition 7e4; the nose bumps' and points 1 and 6's pitch entries, the smooth Cp_min rows' curvature
# through multipliers of the elastic QP); Hildreth's dual ascent then stopped short of its own box (largest bump step 2.5e-4 chord at
# box 0.0625, i.e. four times the box) and the trials kept the same overshooting step. With the key the QP's box excess is also reported.
const BCLAMP = num("bclamp", 0.0); const BCL0 = Ref(0.0)
"(bclamp) B with its eigenvalues clamped to [BCL0 / BCLAMP, BCL0 BCLAMP]."
bclamped(B) = (E = eigen(Symmetric(B)); Matrix(Symmetric(E.vectors * Diagonal(clamp.(E.values, BCL0[] / BCLAMP, BCL0[] * BCLAMP)) * E.vectors')))
"(bclamp) Report a QP step beyond its box (Hildreth stopped short of convergence)."
boxcheck(d, box, what) = (BCLAMP > 0 && maximum(abs, d) > 1.001 * box && say(@sprintf("      (bclamp) the %s step exceeds its box: largest |d| %.3e against box %.3e (x%.2f)", what, maximum(abs, d), box, maximum(abs, d) / box)); nothing)
B = (haskey(kv, "resume") && hasproperty(D, :B)) ? copy(D.B) : Matrix((norm(g) / box) * I, n, n); iters = Int(num("iters", 15)); hist = Any[(it=it0, z=copy(z), Fs=Fs, f=f, c=copy(cu))]
BCLAMP > 0 && (BCL0[] = norm(g) / box; B = bclamped(B); say(@sprintf("bclamp %g: B's eigenvalues held in [%.3e, %.3e] (|g| / box = %.3e at this start)", BCLAMP, BCL0[] / BCLAMP, BCL0[] * BCLAMP, BCL0[])))
save(it) = serialize(joinpath(out, @sprintf("iter_%02d.jls", it)), merge((; it, z, qs, Fs, f, c=cu, scale, names=vnames, Xs=[C.G.X for C in Cs], Ys=[C.G.Y for C in Cs],
    cps=[wall_cp(Cs[k], qs[k])[1] for k in 1:K], outline=outline(z), B, points=srcs, weights=wts, clt=CLT, cpb=CPB, wet=WET, vweights=VWT, vb=VB, trips=[TRANS ? tripsof(k, qs[k]) : (NaN, NaN) for k in 1:K]),
    FLAP ? (; flap=(xh=XH, yh=HINGE[2], blend=FBLEND, dmax=FDMAX, wake=FWAKE, variable=FLAPVAR, angles=[flapang(z, k) for k in 1:K])) : (;),   # (A2) the flap's definition and deflections
    SPLINE ? (; spline=(p=SPD.S.p, U=copy(SPD.S.U), P=spP(z), E=(SPML ? design_directions(SPD.S) : copy(SPD.S.E)), u=copy(SPD.S.u), rmin=RMIN, free=SPJ)) : (;),   # (S1) the design curve (spline_core.jl's form; splinefrom: E the base's own normals, not zeros; its variables move it by design.moves)
    SPML ? (; design=(definition=SPFROM, Uc=copy(SPD.ml.Uc), E=copy(SPD.ml.E), free=copy(SPD.ml.free), zc=zdes(z), Pf=copy(SPD.ml.Sf.P),
                      moves=cat([SPD.ml.T[:, j] .* SPD.ml.E[j:j, :] .* scale[v] for (v, j) in enumerate(SPJ)]...; dims=3))) : (;), csextra()))   # (splinefrom) the design form: the curve is Pf + T (zc E) = Pf + sum_v z_v moves[:, :, v], one B-spline on the base's knots (11 Dec 2026, review finding 7)
save(it0)
for it in it0+1:it0+iters
    global z, qs, Cs, Fs, f, c, cu, g, A, B, box, mu, preds, boxmax
    accepted = false
    for trial in 1:6
        isempty(QPDUMP) || (QPCTX[] = (it=it, trial=trial, what="trial"))
        d, lam = qps(B, g, A, -c, NEQ, box); qpnote("trial"); mu = max(0.5 * mu, 1.5 * maximum(abs, lam), 1e-3)
        boxcheck(d, box, "trial")
        LWDIAG && say("      ", plannedlifts(A * d, c, "trial"))
        zt = z .+ d; qt = [predicted(k, qs[k], preds[k](d)) for k in 1:K]
        PUPDATE && PRED && any(!, WET) && say(@sprintf("      predicted start state: %d cells shortened, the strongest to %.3f of its change", PLIMITED[][1], PLIMITED[][2]))
        for k in 1:K
            (PUPDATE && !WET[k]) && continue                           # `predicted` has made a consistent state; these floors would break its equation of state
            @views qt[k][1, :, :] .= max.(qt[k][1, :, :], 0.5 .* qs[k][1, :, :]); @views qt[k][5, :, :] .= max.(qt[k][5, :, :], 0.3 .* qs[k][5, :, :]); @views qt[k][6, :, :] .= max.(qt[k][6, :, :], 0.3 .* qs[k][6, :, :])
            @views qt[k][4, :, :] .= clamp.(qt[k][4, :, :], 0.0, 1.0)
        end
        ZOLD[] = copy(z); Ct, okt, notet = flows!(zt, qt); ZOLD[] = nothing
        if !okt
            say(@sprintf("   iteration %d, trial %d: box %.3f: a flow did not converge (%s); smaller box", it, trial, box, notet)); BOXLEARN && (boxmax = min(boxmax, box / 2)); box = min(box, maximum(abs, d)) / 2; continue
        end
        # trim (opt-in, 25 Nov 2026): fixed-lift trials. After the trial's flows each point's own pitch is corrected, up to TRIM times,
        # to bring that point's lift back to its target (first with the linear model's lift slope, then by the secant through the
        # last two pitches), re-converging only that point's flow from its own last state; the step d then includes the pitch
        # corrections. Reason: opt_l_cav2, iteration 2: trials with the vapour down by 30 to 48 % and the drag down by 1.1 to 1.7 %
        # refused one after the other because the lift, which the cavity carries, moved by 2e-3 to 5e-3 where the linear model
        # put it at zero, and the second-order correction overshot (+3.5e-3).
        if TRIM > 0
            tnote = String[]
            for k in 1:K
                local ip = NS + k; local sl = A[k, ip] / CS[k]; local ep = functionals(Ct[k], qt[k]).cl - CLT[k]; local nt = 0
                while abs(ep) * CS[k] > VTOL && nt < TRIM && sl != 0 && okt
                    local dl = -ep / sl; ZOLD[] = copy(zt); zt[ip] += dl; local rs = flow!(zt, k, qt[k]); ZOLD[] = nothing; nt += 1
                    rs[2] || (okt = false; notet = @sprintf("point %d: the trimmed flow did not converge (%d steps to %.1e)", k, rs[3], rs[4]); break)
                    Ct[k] = rs[1]; local en = functionals(Ct[k], qt[k]).cl - CLT[k]
                    abs(en - ep) > 1e-13 && (sl = (en - ep) / dl); ep = en
                end
                nt > 0 && push!(tnote, @sprintf("point %d: %d pitch corrections, lift error %+.1e", k, nt, ep))
            end
            if !okt
                say(@sprintf("   iteration %d, trial %d: box %.3f: %s; smaller box", it, trial, box, notet)); box = min(box, maximum(abs, d)) / 2; continue
            end
            isempty(tnote) || (d = zt .- z; say("      lift trim: ", join(tnote, "; ")))
        end
        Ft, ft, ctu = evaluate(zt, Ct, qt); ct = CS .* ctu
        say(@sprintf("   iteration %d, trial %d: box %.3f, largest bump step %.2e chord: weighted drag %.7f (%+.3f %%); %s; least thickness margin %+.2e (flow: %s)",
            it, trial, box, maximum(abs, d[1:NS] .* scale[1:NS]), ft, 100 * (ft - f0) / f0, line(Ft, zt), minimum(ctu[TROW+1:TROW+NT]), notet))
        NLE + NG > 0 && say("      geometric rows: ", join(vcat(LENAMES, GNAMES) .* [@sprintf(" %+.3e", v) for v in vcat(ctu[K+1:NEQ], ctu[TROW+NT+1:NCON])], ", "), NG > 0 ? "; " * geoline(zt) : "")
        CPGROUP && say("      ", grpline(ctu, ct))
        # acceptance: by feasibility first (cav_opt.jl, third version)
        v0 = viol(c); vt = viol(ct); vlin = viol(c .+ A * d); dpred = -(dot(g, d) + 0.5 * dot(d, B * d)); dact = (f - ft) / f0
        okstep = v0 > VTOL ? (vt <= v0 - 0.1 * (v0 - vlin)) : (vt <= max(VTOL, v0) && dact >= 0.1 * dpred && dpred > 0)
        say(@sprintf("      scaled violation %.2e -> %.2e (linearised %.2e); drag decrease %.3e of %.3e predicted: %s", v0, vt, vlin, dact, dpred, okstep ? "accepted" : "refused"))
        # soc (opt-in, 25 Nov 2026): a trial refused for its constraint violation is corrected once before the box is halved. The
        # quadratic programme is solved again with the constraints' values taken at the trial point (K dh = -(c(z + d) - K d): their
        # curvature along d is then in the model, the second-order correction of sequential quadratic programming), and the corrected
        # step dh is tried from the trial's converged flows. Reason: opt_m_w1, iteration 6: three trials refused in a row because the
        # lift moved 3e-4 on a step the linear model put at zero (the nose at a Reynolds number of 1e7), each costing two flows.
        if !okstep && SOC && vt > (v0 > VTOL ? v0 - 0.1 * (v0 - vlin) : max(VTOL, v0))
            isempty(QPDUMP) || (QPCTX[] = (it=it, trial=trial, what="corrected"))
            dh, lamh = qps(B, g, A, -(ct .- A * d), NEQ, box); qpnote("corrected"); zh = z .+ dh; qh = [predicted(k, qt[k], preds[k](dh .- d)) for k in 1:K]
            boxcheck(dh, box, "corrected")
            LWDIAG && say("      ", plannedlifts(A * dh, ct .- A * d, "corrected"))
            for k in 1:K
                (PUPDATE && !WET[k]) && continue
                @views qh[k][1, :, :] .= max.(qh[k][1, :, :], 0.5 .* qt[k][1, :, :]); @views qh[k][5, :, :] .= max.(qh[k][5, :, :], 0.3 .* qt[k][5, :, :]); @views qh[k][6, :, :] .= max.(qh[k][6, :, :], 0.3 .* qt[k][6, :, :])
                @views qh[k][4, :, :] .= clamp.(qh[k][4, :, :], 0.0, 1.0)
            end
            ZOLD[] = copy(zt); Ch, okh, noteh = flows!(zh, qh); ZOLD[] = nothing
            if okh && SOCTRIM                                          # (soctrim) the trial's trim loop on the corrected step, before it is evaluated
                local okm, notem, tnoteh = trimrun!(zh, Ch, qh)
                okm || (okh = false; noteh = notem)
                if okm
                    isempty(tnoteh) || (dh = zh .- z)
                    local erel = [(functionals(Ch[k], qh[k]).cl - CLT[k]) / CLT[k] for k in 1:K]
                    say("      corrected step's lift trim (soctrim): ", isempty(tnoteh) ? "no point needed a correction" : join(tnoteh, "; "), "; lifts before the evaluation, (C_L - C_L*) / C_L*: ",
                        join([@sprintf("point %d %+.3e", k, erel[k]) for k in 1:K], ", "), @sprintf("; largest |.| %.3e", maximum(abs, erel)))
                end
            end
            if okh
                Fh, fh, chu = evaluate(zh, Ch, qh); ch = CS .* chu; vh = viol(ch); dpredh = -(dot(g, dh) + 0.5 * dot(dh, B * dh)); dacth = (f - fh) / f0
                okstep = v0 > VTOL ? (vh <= v0 - 0.1 * (v0 - vlin)) : (vh <= max(VTOL, v0) && dacth >= 0.1 * dpredh && dpredh > 0)
                say(@sprintf("      corrected step (largest bump step %.2e chord): weighted drag %.7f (%+.3f %%); %s (flow: %s)", maximum(abs, dh[1:NS] .* scale[1:NS]), fh, 100 * (fh - f0) / f0, line(Fh, zh), noteh))
                CPGROUP && say("      ", grpline(chu, ch))
                say(@sprintf("      scaled violation %.2e -> %.2e after the correction; drag decrease %.3e of %.3e predicted: %s", v0, vh, dacth, dpredh, okstep ? "accepted" : "refused"))
                okstep && ((d, lam, zt, qt, Ct, Ft, ft, ct, ctu, vt, dact, dpred) = (dh, lamh, zh, qh, Ch, Fh, fh, ch, chu, vh, dacth, dpredh))
            else
                say(@sprintf("      corrected step: a flow did not converge (%s)", noteh))
            end
        end
        if okstep
            gn, Anu, tan_, tgn, predn = gradients(zt, Ct, qt); gn ./= f0; An = CS .* Anu
            sv = d; yv = (gn .- An' * lam) .- (g .- A' * lam); Bs = B * sv; sBs = dot(sv, Bs); sy = dot(sv, yv)       # damped BFGS on the Lagrangian's gradient
            thp = sy >= 0.2 * sBs ? 1.0 : 0.8 * sBs / (sBs - sy); yb = thp .* yv .+ (1 - thp) .* Bs
            B = B .- (Bs * Bs') ./ sBs .+ (yb * yb') ./ dot(sv, yb)
            BCLAMP > 0 && (B = bclamped(B))
            z, qs, Cs, Fs, f, c, cu, g, A, preds = zt, qt, Ct, Ft, ft, ct, ctu, gn, An, predn; accepted = true
            (v0 > VTOL ? vt <= v0 - 0.75 * (v0 - vlin) : dact >= 0.75 * dpred) && maximum(abs, d) >= 0.99 * box && (box = min(2 * box, boxmax))
            break
        end
        box = min(box, maximum(abs, d)) / 2                    # half of the step actually tried: halving a box the step did not reach repeats the same trial (opt_i_2pt, iteration 2)
    end
    accepted || (say("   no acceptable step; stopping"); break)
    push!(hist, (it=it, z=copy(z), Fs=Fs, f=f, c=copy(cu)))
    say(@sprintf("iteration %2d: weighted drag %.7f (%+.3f %% of the baseline)  %s  thickness %s  box %.3f", it, f, 100 * (f - f0) / f0, line(Fs, z), string(round.(thickness(z); digits=5)), box))
    NG > 0 && say("   ", geoline(z))
    GW != 1 && say(r9line(it, z, cu))                                    # (gw) the R9 line
    save(it)
    for key in collect(keys(TRIPOF)); any(key === q for q in qs) || delete!(TRIPOF, key); end   # the trips of states no longer held
    box < 1e-3 && (say("   the trust box is below 1e-3; stopping"); break)
end
for k in 1:K
    L = loads(Cs[k], qs[k]); serialize(joinpath(out, "state_$k.jls"), (; q=qs[k], par=PP[k], X=Cs[k].G.X, Y=Cs[k].G.Y, NIW=GG[k].NIW, NIF=GG[k].NIF, kind=GG[k].kind, loads=L, hist=Float64[],
        args=vcat([tag * "_$k"], runargs(k), WET[k] ? ["wet=1"] : String[], tripargs(k, qs[k]))))
end
serialize(joinpath(out, "history.jls"), hist)
say(@sprintf("END %s: weighted drag %.7f (%+.3f %% of the baseline)  %s", tag, f, 100 * (f - f0) / f0, line(Fs, z))); close(logio)
