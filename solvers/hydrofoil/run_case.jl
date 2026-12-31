# One steady solve of cav_lin.jl: Newton with pseudo-transient continuation from the free stream or from a saved state.
#   julia --startup-file=no --threads=8 --project=src run_case.jl <tag> [key=value ...]
#   keys: sigma (0.842), alpha (4), re (2.05e6), nfoil (256), nwake (64), nnormal (96), dn1 (1e-4), height (5), xin (-1.5), xout (6.83),
#         foil (leroux312, the default: the 12 % NACA 66(mod)-312 | caltech: the tunnel's 9 % NACA 66 (MOD), sharp edge | a path; until 27 Nov 2026 the
#               12 % section was the default under the name "caltech": every earlier mesh of this folder carries it), reboud (none|v1|v2|v3), nreb (10),
#               A foil path ending in .json or .jls (11 Dec 2026) is a section DEFINITION, the one airfoil parametrisation of every solver:
#               mesh=marched (with or without topo=ch) builds its wall ON the exact curve; mesh=tunnel refuses it (cav_lin.jl is_definition).
#         order (2), venkat (5), cprod (300), cdest (5), ratio (100),
#         vortex (0 | f, 27 Nov 2026: the far field carries a Prandtl-Glauert point vortex, its strength relaxed toward U c C_L / 2 by f per step; 0.3; for the
#               free-air marched mesh; at the start of a run the strength is taken from the start state's own lift),
#         kwdiag (0 | c: the k and omega rows of the step's matrix get c omega (V rho) more on their diagonal while the residual is above kwtol (1e-4):
#               the transonic solver's positivity-preserving turbulence step in its simplest form; 1 to 2),
#         kwlag (0 | 1 | 2 | 3 | 4 | 5, 28 Nov 2026: the march's matrix takes the turbulence rows of the transonic and pressure-based solvers' k-omega steps
#               while the residual is above kwexact (1e-6): production lagged, destruction implicit; 2 also holds the eddy viscosity; 3 is 2
#               with the exact source kept in every cell where the production's derivative cannot outgrow the destruction's; 4 is 2 with
#               the momentum equations' eddy viscosity exact (only the turbulent diffusivities of k and omega held); 5 is the exact
#               Jacobian except in cells whose omega has collapsed (below a tenth of every neighbour's), which take level 4's rows; the exact
#               Jacobian below kwexact; the residual and the converged state are unchanged; see KW_LAG in cav_lin.jl),
#         shear_floor (0 | cf: AUSM+-up's shear floor, 0.15), lsq_unit (0 | 1: unit-weight gradients), venkat_chord (0 | kappa: the velocities' limiter with a
#               fixed scale, 0.2) (27 Nov 2026: transfers from the transonic solvers, see cav_lin.jl),
#         accuracy keys (11 Dec 2026, item W112; each 0, off, by default, and with all off the residual and Jacobian are bit for bit the earlier ones;
#               they change the discretisation, so a converged state moves by the size of the defect removed; carried by a saved state's options;
#               see T_CONV in cav_lin.jl): tconv (0 | 1: k and omega (nt) convected with limited second-order face values, kept positive | 2: unlimited,
#               a diagnostic for manufactured solutions), tdiff (0 | 1: their diffusion with the full face gradient, consistent on skewed faces),
#               cutfix (0 | 1: the wake cut's faces as ordinary interior faces), bface (0 | 1: outlet and far-field states from the face values),
#               wallp (0 | 1: wall and slip faces take the face's reconstructed pressure), wallv, wallt (0 | 1: the wall's normal stress, tangential
#               traction by one-sided second-order differences with the viscosity at the wall; `loads` then takes the residual's wall fluxes),
#               vlsq (0 | 1: diagnostic, least-squares gradients in the viscous face gradient),
#         mesh (tunnel, the default | marched, 27 Nov 2026: the transonic solver's FREE-AIR marched mesh with its wake rule; its keys nfoil (256), nwake (96),
#               nnormal (128), dn1 (2e-6), far (30: the outer boundary's distance in chords), te_ds (5e-4), wake_aspect (100); sharp trailing edges only)
#         steps (150), cfl (5), growth (1.5), cflmax (1e6), tol (1e-10), start (a tag whose state is the initial guess),
#         quality (none | sharp: the generator's mesh-quality option)
#         repair (0: k and omega of this many columns beside each outlet are reset from the next column inwards)
#         tlim (3), tupdate (clamp | log: the update of k and omega, see newton!), linesearch (0 | 1: halve the step until the residual falls)
#         mesh surface options (24 Nov 2026, inert at their defaults): le_ds (0: the surface interval at the nose, chords), upper (0: share of the
#         foil cells on the suction side), surface (legacy | curvature), cweight (0.25), ngrowth (1.2: wall-normal growth), smooth (80),
#         te_ds (0: the surface interval at the trailing edge), qrelax (start,ar,ratio,tau_hiar,skew) and qwake (ds_max,far_growth) of the quality option, gates (1)
#         liquid and vapour: mach (0.2: free-stream speed over the liquid's sound speed), eps_pv (0.1: p_v over sigma q), ratio (100)
#         remap (0 | 1: a start state made with other fluid constants keeps its pressure field; the density is recomputed |
#                2, 26 Nov 2026: as 1, and a cell that was at or above the old vapour pressure is not put below the new one: for a
#                step in the cavitation number with the vapour pressure at its real level, where the fixed pressure coefficient
#                would put the liquid beside the cavity below the vapour pressure by more than the vapour pressure itself)
#         solver options (24 Nov 2026, opt-in): src_smooth, upw_smooth, upw_scalar (cav_lin.jl), trust (rel | mix | cell), merit (max | l2: the line search), lu (auto | sym | unsym), wet (0 | 1: wetted flow, no vapour unknown in the solve)
#         lulag (0 | n: keep a factorisation for n further steps and solve those with GMRES preconditioned by it), luits (40), lutol (1e-10)
#         lsolve (direct | reuse | reusemf, 10 Dec 2026, cross-transfer item T1: each step's linear system by GMRES on the CURRENT step matrix, preconditioned
#               by a KEPT factorisation that is renewed when GMRES misses or by the cost rule; reusemf builds no Jacobian on the GMRES steps (exact
#               matrix-free products); the time-accurate first solves, tcorr, tnewton, abound and the adjoint (cav_adjoint.jl) included; read by
#               apply_options!, so the saved state's options carry it; converged answers unchanged, the path within the forcing term; see LSOLVE
#               in cav_lin.jl), lseta (1e-3: the forcing term's ceiling, eta = min(lseta, residual), at least 1e-7), lsits (50: GMRES iterations
#               before a new factorisation), lsatol (1e-12: the adjoint's GMRES tolerance)
#         wdiag (0 | 1, 25 Nov 2026: in the step's matrix a negative own diagonal entry of a cell's k or omega equation has its sign turned;
#         against the Newton step moving omega the wrong way in a cavity's closure cells; the residual and converged answers are unchanged)
#         pupdate (0 | 1, 25 Nov 2026: the step applied in pressure and composition, the density from the equation of state; for stiff liquids),
#         plim (1: with pupdate, the largest change of the pressure in a step, in dynamic pressures)
#         abound (0 | 1, 25 Nov 2026: cells whose composition the step would carry beyond a bound, 0 or 1, are put exactly on it by
#         the step, which is solved again with that; against the stall of a cell at exactly 1 in a stiff-liquid leg; answers unchanged)
#         lsraise (0 | 1, 25 Nov 2026: with linesearch=1 merit=l2, a search that finds no decrease raises the CFL number 30 times, up to cflmax,
#         instead of cutting it: towards the Newton step, which descends where the pseudo-time step does not)
#         lsfree (0 | n, 25 Nov 2026: when the search fails with nothing left to raise it is suspended for n steps taken by the plain rule, from a
#         CFL number a thousand times lower: lets a one-cell cavity front cross to its next place, which a falling residual forbids)
#         cflfeed (0 | 1, 26 Nov 2026: with the l2 search the CFL number follows the search down, as a trust region's radius: a step shortened
#                  below a half lowers it, a failed search divides it by ten instead of raising it; lsraise is then off)
#         sigstep (0 | d, 26 Nov 2026: with timestep=global and a start state, the cavitation number moves from the start state's to this run's by at
#                  most d per accepted time step; no remap)
#         cond_cap (0 | f, 26 Nov 2026: Merkle's condensation of nearly pure vapour no faster than at a density ratio of f; a change of the model,
#                   cav_lin.jl COND_CAP; 100 is the stand-in liquid's own value)
#         pkeep (0 | f, 26 Nov 2026: with pupdate, a cell's pressure does not fall in one step below f times its own, or f times the vapour pressure
#                if it was above that, instead of being put at the guard's floor of 0.03 p_v: for real water, f = 0.5)
#         tdiag (0 | 1, 26 Nov 2026: where a time step's own residual sits when a Newton iteration on it fails: cells, states, what the solve asked
#                and what the update's limits applied, the residual at shorter steps along the same direction)
#         tdamp (0 | n, 26 Nov 2026: a Newton iteration of a time step that does not lower the step's residual is tried at up to n halvings)
#         twdiag (0 | 1: wdiag's turning of negative turbulence diagonals in the matrices of a time step's Newton iterations too),
#         tfree (0 | 1: those iterations go on through a rise of the step's residual, the best iterate kept; pr_0910f: they diverge),
#         tshort (0 | 1: a step the trust region shortened is iterated on its own equation too and refused above tutol),
#         tcell (0 | d: in those iterations each cell's own update is shortened to a composition change of d; the soft cell at a cavity's front),
#         tlocal (0 | 1: the step's own residual of the k and omega rows over each cell's own k and omega: a vapour wall cell's huge omega),
#         tabound (0 | 1: abound's active set of the composition's bounds in the time step's Newton iterations too)
#         prate (0 | 1, 26 Nov 2026: with sigstep or ramp, the increment per time step is proportional to the time step (sigstep and the ramp's step are
#                those of the time step given as cfl), a refused step is retried with both cut, and the time step follows the first solve's residual
#                while the parameter moves; use with a low floor, cflmin=5e-4), tfloor (1 | f: at the smallest time step a step is accepted up to f tutol),
#         tdump (0 | 1: the data of a time step's failed Newton iteration to results/<tag>/tdump.jls, for diag/step_scan.jl and diag/step_kink.jl)
#         tkap (0 | kappa, 27 Nov 2026: a time step's Newton iteration that does not lower the step's residual is taken again DAMPED, kappa times the
#               matrix's own diagonal added, then ten kappa; 0.03: the soft direction at a real-water cavity's front; diag/step_damp.jl),
#         turel (0 | f, 26 Nov 2026: a time step's own residual must also be below f times the steady residual it started from; 0.5 for settling
#                marches: a full step that overshoots the answer across a switch by as much as it started from it is then iterated, not accepted)
#         tprec (0 | f, 26 Nov 2026: the sound speed in the pseudo-time step is cut at f free-stream speeds, so that a stiff liquid marches
#                with the mixture as the stand-in liquid did; f = 5 is the stand-in's own value; the path only)
#         lsfail (0 | m, 26 Nov 2026: with lsfree, the search is also suspended after m poor outcomes in a row, a failure or a step shortened
#                 below a tenth, whatever the CFL number: for legs whose cavity has to grow or shrink by a column, real water)
#         stalltol (0 | t, 25 Nov 2026: with lsfree, the march ends when the search has to be suspended a second time with the residual below t:
#         for the legs of a continuation; the state is then NOT converged to tol)
#         sst_band (0 | delta, 8 Dec 2026, plan item T5: the max of SST's eddy-viscosity limiter smooth over |S F2 / (a1 omega) - 1| < delta; 0.01 is the
#         transonic solver's value; when switched on at a converged state, restart with the exact matrix, not with kwlag above kwexact)
#         rfloor (0.5, 25 Nov 2026: the floor of a face's two densities as a fraction of the saturated vapour's; a cell below it has fluxes that
#         ignore its own density; 0.01 puts the floor out of the way: for legs with the vapour pressure at its real level)
#         time-accurate march (opt-in): timestep (local | global: cfl is then the time step in chord times), tscale (1), tscheme (euler | bdf2:
#         second order in time), tcorr (0: corrections of each time step with the same matrix; use 1 with bdf2), snap (0: a copy of the
#         state every so many chord times in results/<tag>/snaps/), mode (<amp>: start from the start tag's steady state plus its least damped mode),
#         tutol (Inf: a time step whose own residual stays above it after the corrections is refused), tnewton (0: Newton iterations with a new matrix
#         on such a step before it is refused), floorstop (0 | n: stop after n refusals in a row at the smallest step), t0 (the clock at the start)
#         free stream (opt-in): tu (0.001: turbulence intensity), nutinf (0.1: eddy over molecular viscosity; 2 at a Reynolds number of 1e7 for a fully turbulent section)
include(joinpath(@__DIR__, "cav_lin.jl"))
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
foil = foil_path(get(kv, "foil", "leroux312"))                      # (27 Nov 2026: honest names, see cav_lin.jl foil_path; the default is the 12 % section)
alpha = num("alpha", 4.0)
# trans=en [ncrit=9] [en_relax=0.5] [en_passes=12] [en_tol=1e-3] [en_mach=0.02] [en_tmax=1.0: the aft limit of the trips, 7 Dec] (6 Dec 2026, cross-transfer plan item L2; cav_trans.jl): free
# transition. After the march, the transition point of each surface is read from the wall pressure (e^N envelope, or laminar separation),
# the trips (trip_upper / trip_lower, default start 0.5) are moved towards the reading by en_relax and the flow is marched again from its
# last state with the same keys, until a reading is within en_tol chords of the trips or en_passes are done. Needs turb=sa (free-stream
# ratio 3). The saved state carries the trips reached; a run started from such a state (start=) takes its trips unless they are given.
const TRANS_EN = get(kv, "trans", "") == "en"
if TRANS_EN
    get(kv, "turb", "") == "sa" || error("trans=en needs turb=sa")
    if haskey(kv, "start")                                              # a restart continues from the trips its start state reached, unless given
        for x in deserialize(joinpath(RESULTS, kv["start"], "state.jls")).args, k in ("trip_upper", "trip_lower")
            startswith(x, k * "=") && !haskey(kv, k) && (kv[k] = x[length(k)+2:end]; println("trans=en: ", k, " ", kv[k], " from the start state ", kv["start"]))
        end
    end
    haskey(kv, "trip_upper") || (kv["trip_upper"] = "0.5"); haskey(kv, "trip_lower") || (kv["trip_lower"] = "0.5")
end
foreach(println, apply_options!(kv))
TRANS_EN && include(joinpath(@__DIR__, "cav_trans.jl"))   # loaded at the start: a run reads all its code before its first march
P = make_par(; sigma=num("sigma", 0.842), alpha_deg=alpha, Re=num("re", 2.05e6), reboud=Symbol(get(kv, "reboud", "none")), nreb=num("nreb", 10.0),
    order=Int(num("order", 2)), venkat=num("venkat", 5.0), cprod=num("cprod", 300.0), cdest=num("cdest", 5.0), ratio=num("ratio", 100.0),
    mach=num("mach", 0.2), eps_pv=num("eps_pv", 0.1), tu=num("tu", 0.001))
# usemesh=1: the mesh of the start state itself (a design of the optimiser, whose mesh is the baseline's displaced), not one built from the keys
S0 = haskey(kv, "start") ? deserialize(joinpath(RESULTS, kv["start"], "state.jls")) : nothing
G = (S0 !== nothing && num("usemesh", 0) > 0) ? Geo(S0.X, S0.Y, S0.NIW, S0.NIF, S0.kind) : mesh_from_keys(kv)
# (27 Nov 2026, the Leroux chain's void launch: legs at the default 4 deg on a 6-deg channel mesh and state, the inflow 2 deg off the walls.) With
# usemesh=1 the mesh is the start state's, made at ITS angle (a channel's walls follow it): a run at another angle is refused unless both the key
# alpha and anglechange=1 are given (a deliberate change, e.g. on a free-air mesh).
mesh_alpha(S) = (a = S.par.alpha_deg; for x in S.args; startswith(x, "alpha=") && (a = parse(Float64, x[7:end])); end; a)   # a carried state keeps its source's parameters
if S0 !== nothing && num("usemesh", 0) > 0 && abs(mesh_alpha(S0) - alpha) > 1e-9 && !(haskey(kv, "alpha") && num("anglechange", 0) > 0)
    error(string("usemesh=1: the start state's mesh angle is ", mesh_alpha(S0), " deg and this run's ", alpha, " deg (key alpha ",
        haskey(kv, "alpha") ? "given" : "absent: the default", "); pass alpha=", mesh_alpha(S0), ", or anglechange=1 for a deliberate change"))
end
C = Cav(G, P); out = joinpath(RESULTS, tag); mkpath(out)
# sigstep=<d> (26 Nov 2026; with timestep=global and a start state, without remap): the march starts at the START state's cavitation number and
# moves it to this run's (the key sigma) by at most d per accepted time step (cav_lin.jl: newton!'s sigstep)
sigstep = num("sigstep", 0.0); sigtarget = NaN
if sigstep > 0
    (S0 === nothing || get(kv, "timestep", "local") != "global" || num("remap", 0) > 0) && error("sigstep needs a start state and timestep=global, and excludes remap")
    sigtarget = P.sigma; P.sigma = S0.par.sigma; derive!(P)
    println("the cavitation number moves in physical time from ", S0.par.sigma, " to ", sigtarget, " by at most ", sigstep, " per time step")
end
# ramp=<name>:<target>:<step> (26 Nov 2026; with timestep=global and a start state): the setting <name> (cav_lin.jl RAMPABLE: mix_first, src_smooth,
# upw_smooth, upw_scalar, cond_cap, comp_bound, rfloor, upw_harm, mo_smooth, upw_sharm, lim_smooth, nuclei) moves in physical time from this run's value of its own key to <target>, by <step> per accepted
# time step (x1.03: a factor; 0.05: an amount), the time step held meanwhile (cav_lin.jl: newton!'s ramp). The saved state carries the value reached:
# in its args the setting's key is replaced and the ramp dropped, so that later tools rebuild the residual the state was left with.
pramp = nothing; rampname = ""
if haskey(kv, "ramp")
    (S0 === nothing || get(kv, "timestep", "local") != "global") && error("ramp needs a start state and timestep=global")
    rparts = split(kv["ramp"], ':'); rampname = String(rparts[1])
    if rampname == "fluid"
        # ramp=fluid:<mach>,<ratio>,<eps_pv>:<n> (26 Nov 2026): THE FLUID changed in physical time: the liquid's Mach number, the density ratio and the
        # vapour pressure's level go from the START state's to the three given, each along a geometric path in n accepted time steps; at every step the
        # state is carried to the new constants at fixed pressure coefficient (cav_lin.jl remap_state!) and the reference norms are taken anew. This
        # run's own keys mach, ratio and eps_pv are ignored; the saved state carries the constants reached.
        fl1 = parse.(Float64, split(rparts[2], ',')); nfl = parse(Int, rparts[3]); fl0 = (S0.par.mach, S0.par.ratio, S0.par.eps_pv); kfl = Ref(0); sflacc = Ref(0.0); sflcur = Ref(0.0)
        P.mach, P.ratio, P.eps_pv = fl0; derive!(P)
        pramp = (moving=() -> kfl[] < nfl,
            advance! =qq -> begin
                Pold = deepcopy(P); kfl[] += 1; sfl = kfl[] / nfl
                P.mach = fl0[1] * (fl1[1] / fl0[1])^sfl; P.ratio = fl0[2] * (fl1[2] / fl0[2])^sfl; P.eps_pv = fl0[3] * (fl1[3] / fl0[3])^sfl; derive!(P)
                remap_state!(qq, Pold, P); nothing
            end,
            # (prate: the point of the path reached by the last accepted step and the one being tried; a step of fraction f of the nominal)
            pending=() -> sflacc[] < 1,
            try! =(qq, ff) -> begin
                snw = min(1.0, sflacc[] + ff / nfl); snw > 1 - 1e-12 && (snw = 1.0); snw == sflcur[] && return false
                Pold = deepcopy(P); sflcur[] = snw
                P.mach = fl0[1] * (fl1[1] / fl0[1])^snw; P.ratio = fl0[2] * (fl1[2] / fl0[2])^snw; P.eps_pv = fl0[3] * (fl1[3] / fl0[3])^snw; derive!(P)
                remap_state!(qq, Pold, P); kfl[] = snw >= 1 ? nfl : min(nfl - 1, floor(Int, snw * nfl)); true
            end,
            commit! =() -> (sflacc[] = sflcur[]; nothing),
            note=() -> @sprintf("liquid Mach %.4g, ratio %.5g, eps_pv %.4g", P.mach, P.ratio, P.eps_pv),
            ref=() -> reference(C))
        println("the fluid moves in physical time from liquid Mach ", fl0[1], ", ratio ", fl0[2], ", eps_pv ", fl0[3], " to ", fl1[1], ", ", fl1[2], ", ", fl1[3], " in ", nfl, " time steps")
    else
        rref = RAMPABLE[rampname]; rtarget = parse(Float64, rparts[2]); racc = Ref(rref[])
        rfac = startswith(rparts[3], "x") ? parse(Float64, rparts[3][2:end]) : 0.0; radd = startswith(rparts[3], "x") ? 0.0 : parse(Float64, rparts[3])
        pramp = (moving=() -> rref[] != rtarget,
            advance! =qq -> begin
                v = rref[]; w = rfac > 0 ? (rtarget > v ? min(v * rfac, rtarget) : max(v / rfac, rtarget)) : v + clamp(rtarget - v, -radd, radd)
                abs(w - rtarget) <= 1e-12 * max(abs(rtarget), 1.0) && (w = rtarget); rref[] = w; nothing
            end,
            pending=() -> racc[] != rtarget,
            try! =(qq, ff) -> begin
                v = racc[]; w = rfac > 0 ? (rtarget > v ? min(v * rfac^ff, rtarget) : max(v / rfac^ff, rtarget)) : v + clamp(rtarget - v, -radd * ff, radd * ff)
                abs(w - rtarget) <= 1e-12 * max(abs(rtarget), 1.0) && (w = rtarget); w == rref[] && return false
                rref[] = w; true
            end,
            commit! =() -> (racc[] = rref[]; nothing),
            note=() -> @sprintf("%s %.5g", rampname, rref[]))
        println("the setting ", rampname, " moves in physical time from ", rref[], " to ", rtarget, " by ", rparts[3], " per time step")
    end
end
"The arguments a saved state carries: this run's, with a ramped setting at the value it has reached."
sargs0() = pramp === nothing ? ARGS : rampname == "fluid" ?
    vcat([a for a in ARGS if !any(startswith(a, k) for k in ("ramp=", "mach=", "ratio=", "eps_pv="))], [string("mach=", P.mach), string("ratio=", P.ratio), string("eps_pv=", P.eps_pv)]) :
    vcat([a for a in ARGS if !startswith(a, "ramp=") && !startswith(a, rampname * "=")], [string(rampname, "=", RAMPABLE[rampname][])])
sargs() = TRANS_EN ? vcat([a for a in sargs0() if !startswith(a, "trip_upper=") && !startswith(a, "trip_lower=")], [string("trip_upper=", TRIP_UPPER[]), string("trip_lower=", TRIP_LOWER[])]) : sargs0()
q0 = freestream(C); ref = reference(C)     # the free stream's norms; the vapour row has none (taken from the mass row); a floor on the k row
q = S0 === nothing ? q0 : copy(S0.q)
size(q) == size(q0) || error("the start state is on another mesh")
# remap=1: the start state was made with other fluid constants (density ratio, liquid stiffness, vapour pressure level, speed):
# its pressure over the dynamic pressure, velocity over the free-stream speed, composition and the turbulence pair in
# free-stream units are kept, and the density is recomputed from this run's equation of state
nbelow = 0; nclip = 0
if S0 !== nothing && num("remap", 0) > 0
    P0 = S0.par
    for j in axes(q, 3), i in axes(q, 2)
        p0, _ = eos(P0, q[1, i, j], q[4, i, j]); cp = (p0 - P0.pref) / P0.qinf
        # A cell below the old vapour pressure (a cavity's interior) keeps its pressure as a fraction of the vapour pressure:
        # Merkle's source depends on (p_v - p) / p_v, and the fixed pressure coefficient gives such a cell a negative absolute
        # pressure when the vapour pressure's level changes. The floor is inside the guard's range (the raw pressure is zero
        # at psm / 2); the old floor 0.02 p_v was below it and the density came out NEGATIVE (rw_1, 25 Nov 2026: a developed
        # cavity; the inception cases never met the floor).
        pn = p0 < P0.pv ? P.pv * p0 / P0.pv : P.pref + cp * P.qinf; global nbelow += p0 < P0.pv
        # remap=2: the liquid beside a cavity is left AT the new vapour pressure instead of below it. With p_v = 0.02 sigma q a step of
        # 0.021 in sigma lowers the pressure level by 1.08 p_v: the cells within that of p_v came out as liquid at down to 0.03 p_v, Merkle's
        # source there is 300 U / c times the density ratio in volume, and the leg rwb_0990 started at a residual of 0.94 and stayed
        # there (ledger, 26 Nov 2026). At p_v the smoothed switch has half its slope: the step knows that a lower pressure makes vapour.
        (num("remap", 0) >= 2 && p0 >= P0.pv && pn < P.pv) && (pn = P.pv; global nclip += 1)
        pn = max(pn, 0.6 * P.psm)
        q[1, i, j] = rho_of(P, pn, q[4, i, j]); q[2, i, j] *= P.U / P0.U; q[3, i, j] *= P.U / P0.U
        q[5, i, j] *= (P.U / P0.U)^2; q[6, i, j] *= P.U / P0.U
    end
    minimum(view(q, 1, :, :)) > 0 || error("the remapped state has a density that is not positive")
    println("start state remapped at fixed pressure coefficient (density recomputed); ", nbelow, " cells below the vapour pressure kept their pressure as a fraction of it", num("remap", 0) >= 2 ? string("; ", nclip, " cells that were above it left AT the new vapour pressure") : "")
end
# trip_upper=<x/c> trip_lower=<x/c> [trip_ramp=<width, 0.02>] (6 Dec 2026, cross-transfer plan item L1; cav_lin.jl TRIP_ON): laminar ahead of each surface's
# trip station (the production of nt, or of k under SST, rises from 0 to 1 over trip_ramp chords behind it); use with turb=sa and sa_ntinf 3. The keys are
# read by apply_options!, so a saved state carries them to every tool. Check of the field on a mesh: trip_check.jl <tag> <upper> <lower> [ramp].
# sa_init=1 (3 Dec 2026, with turb=sa; cav_lin.jl SA_ON): the start state is an SST state: nt from its k / omega (the eddy viscosity's leading
# form; fv1 is near 1 where the eddy viscosity matters), at least 1e-3 of the free stream's nt; omega at the free stream's value
if SA_ON[] && S0 !== nothing && num("sa_init", 0) > 0
    for j in axes(q, 3), i in axes(q, 2)
        q[5, i, j] = max(q[5, i, j] / q[6, i, j], 1e-3 * P.kinf); q[6, i, j] = P.winf
    end
    println("start state converted from SST: nt = k / omega (at least 1e-3 of the free stream's nt), omega at the free stream's value")
end
# repair=n: k and omega of the n columns beside each outlet are replaced by those of column n + 1 (the same row): a change of the
# initial guess only, for start states whose outlet columns were driven onto the low-omega branch by the old step control
if haskey(kv, "repair")
    nrep = Int(num("repair", 0)); q = copy(q)
    for j in 1:size(q, 3), m in 5:6, i in 1:nrep
        q[m, i, j] = q[m, nrep+1, j]; q[m, size(q, 2)+1-i, j] = q[m, size(q, 2)-nrep, j]
    end
end
# fixomega=f (24 Nov 2026): cells of the start state on the model's low-omega branch are refilled: a cell whose omega is below f
# times the geometric mean of its two neighbours along the row (the same wall distance) takes that mean, and its k theirs; a few
# sweeps, so that a patch several columns wide fills from its edges. A change of the initial guess only; use with sst_guard=1,
# which keeps the solve from falling back.
if haskey(kv, "fixomega")
    ffix = num("fixomega", 0.01); q = copy(q)
    function refill!(q, f)                                              # a function: the count is a local of it
        nfix = 0
        for sweep in 1:8, j in 1:size(q, 3), i in 2:size(q, 2)-1
            wm = sqrt(q[6, i-1, j] * q[6, i+1, j])
            q[6, i, j] < f * wm && (q[6, i, j] = wm; q[5, i, j] = sqrt(q[5, i-1, j] * q[5, i+1, j]); nfix += 1)
        end
        nfix
    end
    println("fixomega: ", refill!(q, ffix), " refills of cells on the low-omega branch (omega below ", ffix, " of its row neighbours' mean)")
end
# mode=<amp> (25 Nov 2026): the start state plus the least damped global mode of the start tag (results/<start>/modes.jls, written by
# cav_modes.jl: the mode with the largest growth rate over all its shifts, real part), scaled so that its largest composition
# change is <amp>. The start of a time-accurate march that must then decay (or grow) at the mode's own rate and frequency: the
# cross-check of the stability analysis and the march.
if haskey(kv, "mode")
    Mo = deserialize(joinpath(RESULTS, kv["start"], "modes.jls")); best = (-Inf, 0, 0)
    for (a, o) in enumerate(Mo.out), k in eachindex(o.lam); real(o.lam[k]) > best[1] && (global best = (real(o.lam[k]), a, k)); end
    lamm = Mo.out[best[2]].lam[best[3]]; vm = reshape(real.(Mo.out[best[2]].vecs[best[3]]), size(q)); amp = num("mode", 0.01) / maximum(abs, view(vm, 4, :, :))
    q = q .+ amp .* vm; @views q[4, :, :] .= clamp.(q[4, :, :], 0.0, 1.0)
    @printf("mode: growth rate %+.5f U/c, St %.5f added with largest composition change %.3g (largest density change %.3g of the free stream's)\n", real(lamm) / P.U, imag(lamm) / (2pi * P.U), num("mode", 0.01), amp * maximum(abs, view(vm, 1, :, :)) / P.rl)
end
# the time-accurate march keeps a clock (continued from the start state's when it has one) and a full-precision series of the loads
tglobal = get(kv, "timestep", "local") == "global"; tclock = Ref(haskey(kv, "t0") ? num("t0", 0.0) : ((tglobal && S0 !== nothing && hasproperty(S0, :t)) ? Float64(S0.t) : 0.0))   # t0=<time>: the clock set by hand (a start state from before the clock was saved)
ser = tglobal ? open(joinpath(out, "series.csv"), "a") : nothing
ser === nothing || (filesize(joinpath(out, "series.csv")) == 0 && println(ser, "step,t,CL,CD,vapour,residual"))
# snap=<dt> (time-accurate march): a copy of the state every <dt> chord times in results/<tag>/snaps/ (pictures of a cycle: field_plot.jl)
snapdt = tglobal ? num("snap", 0.0) : 0.0; nextsnap = Ref(snapdt > 0 ? (floor(tclock[] / snapdt + 1e-9) + 1) * snapdt : Inf); snapdt > 0 && mkpath(joinpath(out, "snaps"))
saved(qq, hh) = (; q=copy(qq), par=P, X=G.X, Y=G.Y, NIW=G.NIW, NIF=G.NIF, kind=G.kind, loads=loads(C, qq), hist=copy(hh), args=sargs(), t=tclock[])
function checkpoint(it, qq, hh)
    it % 10 == 0 && serialize(joinpath(out, "state.jls"), saved(qq, hh))
    tclock[] >= nextsnap[] - 1e-9 && (serialize(joinpath(out, "snaps", @sprintf("state_t%07.3f.jls", tclock[])), saved(qq, hh)); nextsnap[] += snapdt)
end
log = open(joinpath(out, "newton.log"), "a")
println(log, "# ", join(ARGS, ' ')); @printf("%s: %d x %d cells, sigma %.3f, alpha %.2f, Re %.3g, Reboud %s; %d threads\n", tag, G.NI, G.NJ, P.sigma, alpha, P.Re, P.reboud, Threads.nthreads())
solve(qs) = newton!(C, qs; steps=Int(num("steps", 150)), cfl=num("cfl", 5.0), growth=num("growth", 1.5), cflmax=num("cflmax", 1e6), cflmin=num("cflmin", 1e-3), tscale=num("tscale", 1.0), tol=num("tol", 1e-10), cflramp=num("cflramp", 20.0), tlim=num("tlim", 3.0), tupdate=Symbol(get(kv, "tupdate", "clamp")), linesearch=num("linesearch", 0) > 0, trust=Symbol(get(kv, "trust", "rel")), merit=Symbol(get(kv, "merit", "max")), lustrategy=Dict("auto" => 0, "sym" => 3, "unsym" => 1)[get(kv, "lu", "auto")], wet=num("wet", 0) > 0, timestep=Symbol(get(kv, "timestep", "local")), luordering=Dict("default" => 0, "amd" => 1, "metis" => 3, "best" => 4)[get(kv, "luorder", "default")], lureuse=num("lureuse", 0) > 0, lulag=Int(num("lulag", 0)), luits=Int(num("luits", 40)), lutol=num("lutol", 1e-10), tscheme=Symbol(get(kv, "tscheme", "euler")), tcorr=Int(num("tcorr", 0)), tutol=num("tutol", Inf), floorstop=Int(num("floorstop", 0)), tnewton=Int(num("tnewton", 0)), wdiag=num("wdiag", 0) > 0, pupdate=num("pupdate", 0) > 0, plim=num("plim", 1.0), abound=num("abound", 0) > 0, lsraise=num("lsraise", 0) > 0, lsfree=Int(num("lsfree", 0)), stalltol=num("stalltol", 0.0), lsfail=Int(num("lsfail", 0)), tprec=num("tprec", 0.0), cflfeed=num("cflfeed", 0) > 0, sigtarget=sigtarget, sigstep=sigstep, pkeep=num("pkeep", 0.0), tdiag=num("tdiag", 0) > 0, tdamp=Int(num("tdamp", 0)), twdiag=num("twdiag", 0) > 0, tfree=num("tfree", 0) > 0, tshort=num("tshort", 0) > 0, pramp=pramp, tcell=num("tcell", 0.0), tlocal=num("tlocal", 0) > 0, tabound=num("tabound", 0) > 0, tfloor=num("tfloor", 1.0), tdump=(haskey(kv, "tdump") ? joinpath(RESULTS, tag, "tdump.jls") : nothing), prate=num("prate", 0) > 0, turel=num("turel", 0.0), tkap=num("tkap", 0.0), kwdiag=num("kwdiag", 0.0), kwtol=num("kwtol", 1e-4), kwlag=Int(num("kwlag", 0)), kwexact=num("kwexact", 1e-6), series=ser, tclock, ref, log,
    onstep=checkpoint)
q, hist = solve(q)
if TRANS_EN
    for pass in 1:Int(num("en_passes", 12))
        global q, hist
        r = trans_read(C, q; ncrit=num("ncrit", 9.0), mach=num("en_mach", 0.02)); o = (TRIP_UPPER[], TRIP_LOWER[]); w = num("en_relax", 0.5)
        # en_tmax (7 Dec 2026, opt-in; default 1.0, the loop as before): the trips are kept at or ahead of this station, and a reading behind
        # it counts as the station itself in the closing test. A trip so far aft that the ramp of the production (trip_ramp) reaches nothing
        # before the trailing edge leaves a laminar layer that separates and does not reattach (ledger, L4a's reading: the two flows at 4 deg).
        tmax = num("en_tmax", 1.0); rc(x) = tmax < 1.0 ? min(x, tmax) : x
        t = (clamp(o[1] + w * (rc(r.upper) - o[1]), 0.005, tmax), clamp(o[2] + w * (rc(r.lower) - o[2]), 0.005, tmax)); L = loads(C, q)
        gap = max(abs(rc(r.upper) - o[1]), abs(rc(r.lower) - o[2])); ok = gap < num("en_tol", 1e-3)
        line = @sprintf("e^N pass %d: reading upper %.4f (%s) lower %.4f (%s); trips %.4f %.4f%s; CL %.5f CD %.6f; residual/ref %.2e", pass, r.upper, r.how_upper, r.lower, r.how_lower, o[1], o[2],
            ok ? " kept" : @sprintf(" -> %.4f %.4f", t[1], t[2]), L.cl, L.cd, isempty(hist) ? NaN : hist[end])
        println(line); println(log, "# ", line); flush(stdout); flush(log)
        ok && break
        TRIP_UPPER[] = t[1]; TRIP_LOWER[] = t[2]
        q, h2 = solve(q); append!(hist, h2)
    end
end
ser === nothing || close(ser)
L = loads(C, q); serialize(joinpath(out, "state.jls"), (; q, par=P, X=G.X, Y=G.Y, NIW=G.NIW, NIF=G.NIF, kind=G.kind, loads=L, hist, args=sargs(), t=tclock[]))
@printf("DONE %s: CL %.5f CD %.6f vapour %.4e; residual/ref %.2e after %d steps\n", tag, L.cl, L.cd, L.vapour, isempty(hist) ? NaN : hist[end], length(hist))
close(log)
