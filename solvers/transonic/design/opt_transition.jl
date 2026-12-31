# opt_transition.jl (4 Dec 2026; development notes section 119; the user: "Fix the laminar calculations so that they can be used for
# optimization"). Key trans=en (opt-in; default none: nothing changes): drag minimisation with free transition. The RANS (SA) carries
# the smooth trip (build_metrics trip_upper / trip_lower: production ramped from 0 to 1 over 0.02 c) at the e^N transition point of
# each surface, read from the flow's own wall pressure by transition_en/en_bl.jl (XFOIL's laminar integral boundary layer and
# envelope amplification on the RANS edge velocity, laminar separation if first; continuous in the pressure and the geometry).
#   The design's flow is the fixed point: flow converged with trips t, and t = the reading of that flow. Start and every trial
#   iterate the two (eniters, 6 passes; trips moved by enrelax, 1.0, of the difference; converged when they move by less than entol,
#   2e-4 chord); a trial whose trips do not settle is refused like one whose flow does not converge.
#   The gradient is the coupled one: with R(q, X, t(q, X)) = 0, U = dR/dt (central differences of the residual with the trip field
#   rebuilt, step enh 1e-3 chord), V = dt/dq (the reading's derivatives against each wall face's Cp, central differences, carried to
#   the first-row density and temperature of the wall cells), W = dt/dX at fixed q (against each wall face's midpoint), the adjoint
#   of the coupled Jacobian J + U V' comes from the plain factorisation by Sherman-Morrison-Woodbury (two more back-solves):
#   lambda~ = lambda - Z (I + U'Z)^{-1} U'lambda, Z = J^{-T} V; and each node's sensitivity gains - (lambda~' U) W.
# Settings: ncrit (9), tinf (free-stream temperature in K for Sutherland's law at the edge, 300), entol, enrelax, eniters, enh.
# Limits: one design point (no mp2); SA jobs (the trip acts on the SA production).
include(joinpath(@__DIR__, "..", "..", "shared", "transition", "en_bl.jl"))
include(joinpath(@__DIR__, "..", "wall_loads.jl"))
const EN_ON = get(kv, "trans", "none") == "en"
get(kv, "trans", "none") in ("none", "en") || error("trans must be none or en")
const EN_NCRIT = num("ncrit", 9.0); const EN_TINF = num("tinf", 300.0); const EN_TOL = num("entol", 2e-4); const EN_RELAX = num("enrelax", 1.0)
const EN_ITERS = Int(num("eniters", 6)); const EN_H = num("enh", 1e-3)
const EN_CUR = Ref((NaN, NaN))                      # the trips of the accepted design
const EN_LAST = Ref{Any}(nothing)                   # the last reading (for the log)
EN_ON && haskey(kv, "mp2") && error("trans=en: one design point only (no mp2)")
EN_ON && get(set, "turbulence", "sst") != "sa" && error("trans=en needs an SA job (the trip acts on the SA production)")

en_trips(cond) = (Float64(get(cond, "trip_upper", cond["trip"])), Float64(get(cond, "trip_lower", cond["trip"])))
en_set!(cond, t) = (cond["trip_upper"] = t[1]; cond["trip_lower"] = t[2]; cond)

"The wall data of state x on L's mesh (wall_loads: first-row cell pressure, face midpoints)."
en_wall(L, x) = (setq!(L, x); wall_loads(M, L.s, L.nodes.X, L.nodes.Y))
"The e^N reading of wall data w at L's free stream."
en_of(L, w; cp=w.cp, xs=w.x, ys=w.y) = en_transition(xs, ys, cp; mach=L.mach, re=Float64(L.cond["Re"]), ncrit=EN_NCRIT, tinf=EN_TINF)
"The e^N reading of state x on L's mesh."
en_read(L, x) = en_of(L, en_wall(L, x))

const EN_MSTEPS = Int(num("enmarch", 200)); const EN_AGG = Int(num("enagg", 2))
"""(4 Dec 2026) The march of the solver (newton_rans_march!, the drivers' path) from x on L's mesh with L's trips, until the loads
settle to 1e-8 over 20 steps or enmarch (200) steps: after the trips move only the nt row is disturbed, and the direct Newton
cannot carry it (the Newton step drives nt negative in the laminar region in hundreds of cells, every step length is refused;
with nt floored it diverges, in pseudo-time it crawls: transition_en/en_newton_probe.jl on ten_a04), while the march settles the
same coupled problem (drive_case TRANS=en). Returns the new unknowns; the direct Newton and the trim finish from them."""
function en_march!(L, x)
    tm = time(); setq!(L, x); residual(L, x)                                   # fields, ghost cells and eddy viscosity on this state
    m = M.newton_rans_init(L.s; cfl=20.0, agg=(EN_AGG, EN_AGG))
    r = M.newton_rans_march!(L.s, m; nsteps=EN_MSTEPS, cflmax=1e3, growth=1.5, every=10, quiet=true, ref=REF, load_tol=1e-8, window=20,
        rre=(3, 8), blocks=:roe, delta=0.3, lintol=0.05, maxit=40)
    y = getq(L); w = worst(L, y)
    say(@sprintf("         (march after the trips moved: %d steps, loads settled %s, largest residual over cold %.1e; %.0f s)", r.steps, r.converged, w, time() - tm))
    y
end

"""Iterate trips and flow to the fixed point from (L, x) on L's mesh: `solve(L, x)` returns (L, x, cl, cd) or nothing for the
current trips. Returns (L, x, cl, cd, passes) or nothing (no converged flow, or the trips did not settle)."""
function en_fixed_point(L, x, solve; label="")
    cl, cd = loads(L, x)
    for it in 1:EN_ITERS
        r = en_read(L, x); t = en_trips(L.cond); tn = (r.upper, r.lower); d = maximum(abs.(tn .- t)); EN_LAST[] = r
        say(@sprintf("      %se^N pass %d: reading upper %.5f (%s), lower %.5f (%s); trips %.5f %.5f; difference %.2e%s", label, it, r.upper, r.how_upper,
            r.lower, r.how_lower, t..., d, d < EN_TOL ? " (settled)" : ""))
        d < EN_TOL && return (L, x, cl, cd, it - 1)
        en_set!(L.cond, t .+ EN_RELAX .* (tn .- t))
        Lm = lin_on_nodes(L, L.nodes); set_alpha!(Lm, x, L.alpha); x = en_march!(Lm, x); L = Lm   # the new trips' field, the march first
        res = solve(L, x)
        res === nothing && return nothing
        L, x, cl, cd = res
    end
    r = en_read(L, x); d = maximum(abs.((r.upper, r.lower) .- en_trips(L.cond)))
    d < EN_TOL ? (L, x, cl, cd, EN_ITERS) : (say(@sprintf("      %se^N: the trips did not settle in %d passes (difference %.2e)", label, EN_ITERS, d)); nothing)
end

"""The coupled adjoint (see the header): corrects lamL, lamD and lamM (empty when unused) in place; returns the node terms
(per surface node i of `nodes`: dt/dx_i and dt/dy_i for the two surfaces) and the coefficients lambda~' U."""
function en_adjoint_fix!(L, x, Fl, lams...)
    t0 = time(); cond = L.cond; t = en_trips(cond); N = length(x); s = L.s; nvl = nv(L)
    # U: dR/dt, the trip field rebuilt on L's mesh
    function Rwith(tt)
        en_set!(cond, tt); Lp = lin_on_nodes(L, L.nodes); residual(Lp, x)
    end
    U = zeros(N, 2)
    for k in 1:2
        tp = collect(t); tp[k] += EN_H; tm = collect(t); tm[k] -= EN_H
        U[:, k] = (Rwith(Tuple(tp)) .- Rwith(Tuple(tm))) ./ (2EN_H)
    end
    en_set!(cond, t); setq!(L, x)
    # V: dt/dq through each wall face's Cp (first-row density and temperature); W: dt/d(face midpoint)
    w = en_wall(L, x); nf = length(w.x); base = en_of(L, w)
    cs2 = Float64(M._gas_cs2(Float64)); qinf = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2)
    g = s.g; hc = 1e-5; hg = 1e-6
    dcp = zeros(nf, 2); dfx = zeros(nf, 2); dfy = zeros(nf, 2)
    for k in 1:nf
        c = copy(w.cp); c[k] += hc; rp = en_of(L, w; cp=c); c[k] -= 2hc; rm = en_of(L, w; cp=c)
        dcp[k, 1] = (rp.upper - rm.upper) / (2hc); dcp[k, 2] = (rp.lower - rm.lower) / (2hc)
        xx = copy(w.x); xx[k] += hg; rp = en_of(L, w; xs=xx); xx[k] -= 2hg; rm = en_of(L, w; xs=xx)
        dfx[k, 1] = (rp.upper - rm.upper) / (2hg); dfx[k, 2] = (rp.lower - rm.lower) / (2hg)
        yy = copy(w.y); yy[k] += hg; rp = en_of(L, w; ys=yy); yy[k] -= 2hg; rm = en_of(L, w; ys=yy)
        dfy[k, 1] = (rp.upper - rm.upper) / (2hg); dfy[k, 2] = (rp.lower - rm.lower) / (2hg)
    end
    V = zeros(N, 2)
    for k in 1:nf
        i = s.NIW + k; rho = Float64(s.rho[i+g, g+1]); T = Float64(s.T[i+g, g+1])
        kr = 1 + nvl * (i - 1); kt = 4 + nvl * (i - 1)                       # density and temperature of wall cell (i, 1)
        for m in 1:2
            V[kr, m] = dcp[k, m] * cs2 * T / qinf; V[kt, m] = dcp[k, m] * rho * cs2 / qinf
        end
    end
    Z = hcat(Fl' \ V[:, 1], Fl' \ V[:, 2]); M2 = [1.0 0.0; 0.0 1.0] .+ U' * Z
    coef = Vector{Vector{Float64}}()
    for lam in lams
        isempty(lam) && (push!(coef, zeros(2)); continue)
        lam .-= Z * (M2 \ (U' * lam)); push!(coef, U' * lam)
    end
    # node derivatives: node NIW + m is shared by faces m - 1 and m (face k joins nodes NIW + k and NIW + k + 1)
    nodex = Dict{Int,NTuple{2,Float64}}(); nodey = Dict{Int,NTuple{2,Float64}}()
    for i in s.NIW+2:s.NIW+s.NIF
        m = i - s.NIW
        nodex[i] = (0.5 * (dfx[m-1, 1] + dfx[m, 1]), 0.5 * (dfx[m-1, 2] + dfx[m, 2]))
        nodey[i] = (0.5 * (dfy[m-1, 1] + dfy[m, 1]), 0.5 * (dfy[m-1, 2] + dfy[m, 2]))
    end
    say(@sprintf("   e^N coupling: reading %.5f / %.5f (trips %.5f / %.5f); |dR/dt| %.2e %.2e, |dt/dq| %.2e %.2e; SMW matrix [%.3e %.3e; %.3e %.3e] (%.0f s)",
        base.upper, base.lower, t..., norm(U[:, 1]), norm(U[:, 2]), norm(V[:, 1]), norm(V[:, 2]), M2..., time() - t0))
    (coef=coef, nodex=nodex, nodey=nodey)
end
"The node term of functional f (1 lift, 2 drag, 3 moment) for a displacement (ux, uy) of surface node i."
en_node(ctx, f, i, ux, uy) = ctx === nothing ? 0.0 :
    sum(ctx.coef[f][m] * (ctx.nodex[i][m] * ux + ctx.nodey[i][m] * uy) for m in 1:2)
