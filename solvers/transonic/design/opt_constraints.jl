# Stage 21 (development notes section 115): the constraints and the step of optimize_airfoil.jl beyond run E. Included by it after its own
# functions; uses its globals (TMIN, TLOC, XA, XB, STATIONS, AMIN, XM, XLE, the JXfoil settings, `smooth`, `say`, `kv`, `num`).
#
# GEOMETRIC LOWER BOUNDS (all opt-in; every number is a key of the command line):
#   spars=0.15,0.65  or  spars=0.15:0.095,0.65:0.07   thickness at each spar station not below the value given, or, with no
#        value, not below `sparfrac` (1.0) times the seed's thickness there;
#   rle=seed | <chords>   the nose radius not below it (`rlefrac`, 1.0, multiplies the seed's). The radius is read from the
#        thickness t at x/c = `xle` (0.005) as t^2 / (8 x), exact for a parabolic nose, so the bound is a thickness bound there;
#   area=seed | <area>    the enclosed area not below it (`areafrac`, 1.0, multiplies the seed's; `amin` is the smallest step size);
#   envelope=<tref>:<frac>  (optimize_airfoil.jl, 28 Nov 2026) the thickness between xfrom and xto not below frac times the
#        thickness of the symmetric NACA section of thickness tref, in place of the constant tlocal: the range bound is then held
#        on the margin t - frac t_NACA (range_values, bound RANGE_B = 0) at its local minima.
# LOWER BOUNDS ON FUNCTIONALS OF THE FLOW:
#   cmmin=seed | <value>  the pitching-moment coefficient about (`xm`, 0) (0.25; nose-up positive) not below it (`cmmargin`, 0,
#        is subtracted from the seed's); needs one more adjoint solve per iteration;
#   clmax=seed | <value>  the maximum lift coefficient of the LOW-SPEED polar not below it (`clmaxfrac`, 1.0, multiplies the
#        seed's): computed by JXfoil (third_party/JXfoil: XFOIL's coupled panel and integral boundary-layer method, free
#        transition, incompressible) at the Reynolds number `stall_re` (the job's) and `stall_ncrit` (9), by `jxworkers` (4)
#        worker processes (jx_worker.jl). Its shape gradient is a finite difference along smooth displacement fields.
# STEP: method=sd | cg (Polak-Ribiere conjugate directions in the smooth metric); steprule=double | quad (the next step size from
# the parabola through the last step's actual and predicted change).

"Area enclosed by an outline."
function area_of(px, py)
    n = length(px); acc = 0.0
    for k in 1:n; j = k == n ? 1 : k + 1; acc += px[k] * py[j] - px[j] * py[k]; end
    abs(acc) / 2
end
"Nose radius of an outline (chords): t^2 / (8 x) from the thickness t at the station XLE."
nose_radius(px, py) = thickness_at(px, py, XLE).t^2 / (8 * XLE)

"Value of a geometric bound `c` on the outline (fs, ts: the sampled thickness of the range)."
bound_value(c, qx, qy, fs, ts) = c.kind === :tmax ? max_thickness(qx, qy).t : c.kind === :range ? minimum(ts[abs.(fs .- c.f) .<= 0.06]) :
                                 c.kind === :station ? thickness_at(qx, qy, c.f).t : area_of(qx, qy)

"""The outline moved along its normals by the node displacements d (interior nodes), then rescaled to unit chord and pushed back
inside the geometric lower bounds it has crossed, each along the smooth field of the bound concerned: the maximum thickness, the
thickness between XA and XB (a station answers for the thickness within 0.06 chord of it), the thickness at the spar and nose
stations, the area. `cons` holds the bounds known before the step (kind, f: the station, g: the gradient, d: the smooth field,
b: the bound, name); bounds crossed only by the step are added. Returns the new outline, the chord scale, the maximum thickness,
the smallest thickness of the range with its station, and the number of passes."""
function retract_bounds(px, py, d, gr, cons)
    cons = copy(cons); qx = copy(px); qy = copy(py)
    qx[2:end-1] .+= d .* gr.nx; qy[2:end-1] .+= d .* gr.ny
    KINK > 0 && unkink!(qx, qy)                                                             # (key kink, 30 Nov 2026) the concave kinks near the nose smoothed
    scale = 1.0; its = 0
    for k in 1:16
        qx, qy, s = rescale_chord(qx, qy); scale *= s; its = k
        for fst in low_stations(qx, qy, -1e-10)                                             # range stations where the step has crossed the bound
            any(c -> c.kind === :range && abs(c.f - fst) < 0.06, cons) && continue
            g = thickness_gradient(thickness_at(px, py, fst), gr)
            push!(cons, (kind=:range, f=fst, g=g, d=smooth(g, gr), b=RANGE_B, name=ENVT > 0 ? @sprintf("envelope at x/c %.3f", fst) : @sprintf("thickness at x/c %.3f", fst)))
        end
        for s_ in STATIONS                                                                  # spar and nose stations crossed by the step
            (thickness_at(qx, qy, s_.x).t < s_.b - 1e-10 && !any(c -> c.kind === :station && c.f == s_.x, cons)) || continue
            g = thickness_gradient(thickness_at(px, py, s_.x), gr); push!(cons, (kind=:station, f=s_.x, g=g, d=smooth(g, gr), b=s_.b, name=s_.name))
        end
        if AMIN > 0 && area_of(qx, qy) < AMIN - 1e-10 && !any(c -> c.kind === :area, cons)
            g = ones(length(gr.x)); push!(cons, (kind=:area, f=NaN, g=g, d=smooth(g, gr), b=AMIN, name="area"))
        end
        fs, ts = range_values(qx, qy)                                                       # (with the envelope: the margin over it)
        v = [c.b - bound_value(c, qx, qy, fs, ts) for c in cons]                           # positive where a bound is crossed
        act = findall(>(1e-10), v)
        (isempty(act) && abs(s - 1) < 1e-10) && break
        isempty(act) && continue
        G = [sum(gr.ds .* cons[i].g .* cons[j].d) for i in act, j in act]                   # gain of bound i per unit of field j
        c = pinv(G; rtol=1e-8) * v[act]
        for (m, j) in enumerate(act); qx[2:end-1] .+= c[m] .* cons[j].d .* gr.nx; qy[2:end-1] .+= c[m] .* cons[j].d .* gr.ny; end
    end
    rm = ENVT > 0 ? envelope_min(qx, qy) : range_min(qx, qy)
    qx, qy, scale, max_thickness(qx, qy).t, rm[1], rm[2], its
end

# ---- pitching moment --------------------------------------------------------------------------------------------------------------
"""Lift, drag and pitching-moment coefficient carried by each wall face: the arithmetic of exact_lin.jl's face_loads, with the
moment of each face's force about (XM, 0), nose-up positive, chord 1."""
function face_loads3(L)
    s = L.s; g = s.g; n = s.NIF; cs2 = Float64(M._gas_cs2(eltype(s.rho))); X, Y = L.nodes.X, L.nodes.Y
    cl = zeros(n); cd = zeros(n); cm = zeros(n); q = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2); ca = Float64(s.ca); sa = Float64(s.sa)
    for (k, i) in enumerate(s.NIW+1:s.NIW+s.NIF)
        r = Float64(s.rho[i+g, g+1]); T = s.T[i+g, g+1]; u = Float64(s.ux[i+g, g+1]); v = Float64(s.uy[i+g, g+1])
        sx = Float64(s.Sjx1_h[i]); sy = Float64(s.Sjy1_h[i]); Sf = sqrt(sx^2 + sy^2); d1 = 0.5 * Float64(s.vol1_h[i]) / Sf + 1e-30
        pw = r * cs2 * Float64(T); fx = -pw * sx; fy = -pw * sy
        muw = s.air_sutherland != Int32(0) ? Float64(s.rho_inf) * Float64(s.nu_lam) * Float64(M._mufac(T, s.suth)) * Sf / d1 :
              r * Float64(s.nu_lam) * Sf / d1 * Float64(M._mufac(T, s.suth))
        tx, ty = M._wall_stokes_traction(u, v, sx / Sf, sy / Sf, muw); fx += tx; fy += ty
        xf = 0.5 * (X[i, 1] + X[i+1, 1]); yf = 0.5 * (Y[i, 1] + Y[i+1, 1])
        cl[k] = (fy * ca - fx * sa) / q; cd[k] = (fx * ca + fy * sa) / q; cm[k] = -((xf - XM) * fy - yf * fx) / q
    end
    cl, cd, cm
end
"Pitching-moment coefficient at the unknowns x."
cm_total(L, x) = (setq!(L, x); sum(face_loads3(L)[3]))
"Gradient of the pitching-moment coefficient with respect to the unknowns (central differences on the wall cells, as load_gradient)."
function cm_gradient(L, x; rel=1e-6)
    s = L.s; g = s.g; N = nunk(L); setq!(L, x); gm = zeros(N); u = max(hypot(Float64(s.uxi), Float64(s.uyi)), 1e-3)
    for (v, A) in enumerate((s.rho, s.ux, s.uy, s.T)), i in s.NIW+1:s.NIW+s.NIF
        a0 = A[i+g, 1+g]; h = v in (2, 3) ? rel * u : rel * abs(a0); k = i - s.NIW
        A[i+g, 1+g] = a0 + h; mp = face_loads3(L)[3][k]; A[i+g, 1+g] = a0 - h; mm = face_loads3(L)[3][k]; A[i+g, 1+g] = a0
        gm[v+nv(L)*((i-1)+s.NI*(1-1))] = (mp - mm) / (2h)                                      # only this cell's own face changes
    end
    gm
end

# ---- gradient ---------------------------------------------------------------------------------------------------------------------
"""At the trimmed state x of L: the factorisation; the node sensitivities of C_L and C_D (and of C_m when `moment`) to a normal
displacement of each surface node, per unit surface length (as shape_run.jl: the node's mesh line moves with it, faded over DECAY
chords; nodes `P` apart are displaced together); the node coordinates, lengths and outward normals; the derivatives with respect
to the incidence.
xy=true (param=spline, 30 Nov 2026; default false, unchanged): the sensitivities to x and to y displacements of each node instead
(the node's mesh line moved along x or y, faded as above), returned as totals per node (gxL, gyL, gxD, gyD, gxM, gyM), with sL, sD
and sM their normal projections per unit surface length."""
function gradients(L, x; eps=1e-7, P=8, moment=false, xy=false)
    s = L.s; nd = L.nodes; N = nunk(L); NI, NJ, NIW, NIF = s.NI, s.NJ, s.NIW, s.NIF; uinf = hypot(Float64(s.uxi), Float64(s.uyi))
    J, _ = jacobian(L, x; verbose=false); Fl = direct_lu(J)
    gl, gd = load_gradient(L, x); lamL = Fl' \ gl; lamD = Fl' \ gd
    lamM = moment ? Fl' \ cm_gradient(L, x) : zeros(0)
    # (4 Dec 2026, trans=en: opt_transition.jl) the adjoint of the coupled flow and e^N trips, and the trips' node terms
    ENC = (isdefined(Main, :EN_ON) && Main.EN_ON) ? en_adjoint_fix!(L, x, Fl, lamL, lamD, lamM) : nothing
    Ga, cla, cda = alpha_partials(L, x); dLa = cla - dot(lamL, Ga); dDa = cda - dot(lamD, Ga)
    dMa = moment ? -dot(lamM, Ga) : 0.0                                                     # the moment about a point fixed to the section has no explicit incidence term
    nodes = collect(NIW+2:NIW+NIF); X0, Y0 = nd.X, nd.Y
    function geo(i)
        tx = X0[i+1, 1] - X0[i-1, 1]; ty = Y0[i+1, 1] - Y0[i-1, 1]; nx, ny = ty, -tx; nn = hypot(nx, ny); nx /= nn; ny /= nn
        (nx * (X0[i, 2] - X0[i, 1]) + ny * (Y0[i, 2] - Y0[i, 1])) < 0 && ((nx, ny) = (-nx, -ny))
        w = zeros(NJ + 1); sd = 0.0
        for j in 1:NJ+1
            j > 1 && (sd += hypot(X0[i, j] - X0[i, j-1], Y0[i, j] - Y0[i, j-1]))
            t = min(sd / DECAY, 1.0); w[j] = 1 - 3t^2 + 2t^3
        end
        nx, ny, w
    end
    G = Dict(i => geo(i) for i in nodes)
    ds = Dict(i => 0.5 * (hypot(X0[i+1, 1] - X0[i, 1], Y0[i+1, 1] - Y0[i, 1]) + hypot(X0[i, 1] - X0[i-1, 1], Y0[i, 1] - Y0[i-1, 1])) for i in nodes)
    function displaced(list, e)
        X = copy(X0); Y = copy(Y0)
        for i in list
            nx, ny, w = G[i]
            for j in 1:NJ+1; X[i, j] += e * nx * w[j]; Y[i, j] += e * ny * w[j]; end
        end
        (X=X, Y=Y, NIW=nd.NIW, NIF=nd.NIF, NI=nd.NI, NJ=nd.NJ)
    end
    function evaluate(list, e)
        Lp = lin_on_nodes(L, displaced(list, e)); R = residual(Lp, x); fcl, fcd, fcm = face_loads3(Lp)
        R, fcl, fcd, fcm
    end
    cellrange(i) = max(1, i - 4):min(NI, i + 3)
    function window_dot(lam, dG, i)
        acc = 0.0
        nvl = nv(L)
        for j in 1:NJ, ii in cellrange(i), v in 1:nvl
            k = v + nvl * ((ii - 1) + NI * (j - 1)); acc += lam[k] * dG[k]
        end
        acc
    end
    # (W1.11c, development notes 157; reviewed REVIEW_W111C_LEFIX.md, installed 11 Dec 2026) with trips set, make_solver builds the trip field with trip_side=:wall_order:
    # each column's trip station is measured on the chord line from the leading-edge node (the wall node farthest from the
    # trailing-edge midpoint, cmesh_metrics.jl), so displacing that node moves both trip ramps, far outside its window. That node
    # is displaced alone and credited with the full dot over every cell (two more residual pairs per direction); the other nodes
    # keep their groups and windows. Without trips (the ramp station, raw x) nothing changes.
    tu_ = Float64(get(L.cond, "trip_upper", L.cond["trip"])); tl_ = Float64(get(L.cond, "trip_lower", L.cond["trip"]))
    LEN = 0
    if tu_ > 0 || tl_ > 0
        tex_ = 0.5 * (X0[NIW+1, 1] + X0[NIW+NIF+1, 1]); tey_ = 0.5 * (Y0[NIW+1, 1] + Y0[NIW+NIF+1, 1])
        LEN = argmax(i -> (X0[i, 1] - tex_)^2 + (Y0[i, 1] - tey_)^2, NIW+1:NIW+NIF+1)
    end
    groups = [[i for i in nodes if (i - NIW - 2) % P == c && i != LEN] for c in 0:P-1]
    LEN in nodes && push!(groups, [LEN])
    full_dot(lam, dG) = (nc_ = nv(L) * NI * NJ; dot(view(lam, 1:nc_), view(dG, 1:nc_)))
    node_dot(lam, dG, i) = i == LEN ? full_dot(lam, dG) : window_dot(lam, dG, i)
    if xy
        # param=spline: the same construction with each node's mesh line moved along x, then along y
        function displaced_dir(list, e, ux, uy)
            X = copy(X0); Y = copy(Y0)
            for i in list
                w = G[i][3]
                for j in 1:NJ+1; X[i, j] += e * ux * w[j]; Y[i, j] += e * uy * w[j]; end
            end
            (X=X, Y=Y, NIW=nd.NIW, NIF=nd.NIF, NI=nd.NI, NJ=nd.NJ)
        end
        hs = Dict{Symbol,Dict{Int,Float64}}()
        for (ux, uy, tg) in ((1.0, 0.0, "x"), (0.0, 1.0, "y"))
            hL = Dict{Int,Float64}(); hD = Dict{Int,Float64}(); hM = Dict{Int,Float64}()
            for list in groups
                Lp = lin_on_nodes(L, displaced_dir(list, eps, ux, uy)); Rp = residual(Lp, x); clp, cdp, cmp_ = face_loads3(Lp)
                Lm = lin_on_nodes(L, displaced_dir(list, -eps, ux, uy)); Rm = residual(Lm, x); clm, cdm, cmm = face_loads3(Lm)
                dG = (Rp .- Rm) ./ (2eps); dcl = (clp .- clm) ./ (2eps); dcd = (cdp .- cdm) ./ (2eps); dcm = (cmp_ .- cmm) ./ (2eps)
                for i in list
                    f = i - NIW; rng = max(1, f - 1):min(NIF, f); pL = sum(dcl[rng]); pD = sum(dcd[rng]); pM = sum(dcm[rng])
                    vort = L.vortex ? -0.5 * uinf * pL : 0.0
                    hL[i] = pL - node_dot(lamL, dG, i) - (L.vortex ? lamL[N] * vort : 0.0)
                    hD[i] = pD - node_dot(lamD, dG, i) - (L.vortex ? lamD[N] * vort : 0.0)
                    hM[i] = moment ? pM - node_dot(lamM, dG, i) - (L.vortex ? lamM[N] * vort : 0.0) : 0.0
                    ENC === nothing || (hL[i] -= en_node(ENC, 1, i, ux, uy); hD[i] -= en_node(ENC, 2, i, ux, uy); moment && (hM[i] -= en_node(ENC, 3, i, ux, uy)))
                end
            end
            hs[Symbol("L" * tg)] = hL; hs[Symbol("D" * tg)] = hD; hs[Symbol("M" * tg)] = hM
        end
        setq!(L, x)
        dsv = [ds[i] for i in nodes]; nxv = [G[i][1] for i in nodes]; nyv = [G[i][2] for i in nodes]
        col(k) = [hs[k][i] for i in nodes]
        gxL, gyL, gxD, gyD, gxM, gyM = col(:Lx), col(:Ly), col(:Dx), col(:Dy), col(:Mx), col(:My)
        return (x=[X0[i, 1] for i in nodes], y=[Y0[i, 1] for i in nodes], ds=dsv, nx=nxv, ny=nyv,
                sL=(gxL .* nxv .+ gyL .* nyv) ./ dsv, sD=(gxD .* nxv .+ gyD .* nyv) ./ dsv, sM=(gxM .* nxv .+ gyM .* nyv) ./ dsv,
                dLa=dLa, dDa=dDa, dMa=dMa, Fl=Fl, Ga=Ga, gl=gl, cla=cla, gxL=gxL, gyL=gyL, gxD=gxD, gyD=gyD, gxM=gxM, gyM=gyM)
    end
    gL = Dict{Int,Float64}(); gD = Dict{Int,Float64}(); gM = Dict{Int,Float64}()
    for list in groups
        Rp, clp, cdp, cmp_ = evaluate(list, eps); Rm, clm, cdm, cmm = evaluate(list, -eps)
        dG = (Rp .- Rm) ./ (2eps); dcl = (clp .- clm) ./ (2eps); dcd = (cdp .- cdm) ./ (2eps); dcm = (cmp_ .- cmm) ./ (2eps)
        for i in list
            f = i - NIW; rng = max(1, f - 1):min(NIF, f); pL = sum(dcl[rng]); pD = sum(dcd[rng]); pM = sum(dcm[rng])
            vort = L.vortex ? -0.5 * uinf * pL : 0.0
            gL[i] = pL - node_dot(lamL, dG, i) - (L.vortex ? lamL[N] * vort : 0.0)
            gD[i] = pD - node_dot(lamD, dG, i) - (L.vortex ? lamD[N] * vort : 0.0)
            moment && (gM[i] = pM - node_dot(lamM, dG, i) - (L.vortex ? lamM[N] * vort : 0.0))
            if ENC !== nothing
                nx_, ny_ = G[i][1], G[i][2]; gL[i] -= en_node(ENC, 1, i, nx_, ny_); gD[i] -= en_node(ENC, 2, i, nx_, ny_); moment && (gM[i] -= en_node(ENC, 3, i, nx_, ny_))
            end
        end
    end
    setq!(L, x)
    (x=[X0[i, 1] for i in nodes], y=[Y0[i, 1] for i in nodes], ds=[ds[i] for i in nodes], nx=[G[i][1] for i in nodes], ny=[G[i][2] for i in nodes],
     sL=[gL[i] / ds[i] for i in nodes], sD=[gD[i] / ds[i] for i in nodes], sM=moment ? [gM[i] / ds[i] for i in nodes] : zeros(length(nodes)),
     dLa=dLa, dDa=dDa, dMa=dMa, Fl=Fl, Ga=Ga, gl=gl, cla=cla)
end

# ---- the low-speed maximum lift (JXfoil workers) ----------------------------------------------------------------------------------
const JXDIR = joinpath(OUT, "jx"); const JXRUN = string(round(Int, time())); const JXCOUNT = Ref(0)
"(4 Dec 2026) Read a worker's result file; a just-renamed file can be locked on Windows for a moment (rcl_1 died on `Permission denied`): retry for up to 60 s."
function jx_readlines(f)
    for t in 1:120
        try; return readlines(f); catch e; (e isa SystemError && t < 120) || rethrow(); sleep(0.5); end
    end
end
"Start the JXfoil worker processes (their logs and process ids are in the run's jx folder)."
function jx_start()
    mkpath(JXDIR); rm(joinpath(JXDIR, "stop"); force=true)
    proj = get(ENV, "JXFOIL_PROJECT", joinpath(REPO_PUBLIC, "third_party", "JXfoil")); exe = joinpath(Sys.BINDIR, Base.julia_exename())   # (2 Dec 2026) override
    for w in 1:JXW
        cmd = `$exe --startup-file=no --threads=1 --project=$proj $(joinpath(@__DIR__, "jx_worker.jl")) $JXDIR worker=$w`
        run(pipeline(cmd; stdout=joinpath(JXDIR, "worker_$w.log"), stderr=joinpath(JXDIR, "worker_$w.err")); wait=false)
    end
    say("   ", JXW, " JXfoil workers started (", JXDIR, ")")
end
jx_stop() = isdir(JXDIR) && touch(joinpath(JXDIR, "stop"))
"Maximum lift coefficient of each outline (px, py) by the JXfoil workers: (value, incidence, status) each."
function jx_clmax(outlines; a0, a1, da=1.0, timeout=2400.0)
    ids = String[]
    for (qx, qy) in outlines
        JXCOUNT[] += 1; id = JXRUN * "_" * lpad(JXCOUNT[], 5, '0'); push!(ids, id)
        open(joinpath(JXDIR, "req_" * id * ".par"), "w") do io               # (1 Dec 2026) key clmaxspike: the worker's spike test
            CLMAX_ROBUST ? println(io, "clmax2 ", STALL_RE, " ", STALL_NCRIT, " ", a0, " ", a1, " ", da, " ", CLMAX_RTOL, " ", CLMAX_FIT) :   # (2 Dec 2026)
            println(io, STALL_RE, " ", STALL_NCRIT, " ", a0, " ", a1, " ", da, CLMAX_SPIKE > 0 ? " $(CLMAX_SPIKE)" : "")
        end
        tmp = joinpath(JXDIR, "tmp_" * id * ".dat")
        open(tmp, "w") do io
            println(io, "OUTLINE_", id)
            for k in length(qx):-1:1; @printf(io, "%.12f %.12f\n", qx[k], qy[k]); end       # upper trailing edge -> nose -> lower trailing edge
        end
        mv(tmp, joinpath(JXDIR, "req_" * id * ".dat"))
    end
    t0 = time(); out = Vector{Tuple{Float64,Float64,String}}(undef, length(ids))
    for (k, id) in enumerate(ids)
        f = joinpath(JXDIR, "res_" * id * ".txt")
        while !isfile(f)
            time() - t0 > timeout && error("the JXfoil workers did not answer request ", id, " within ", timeout, " s (see ", JXDIR, ")")
            sleep(0.5)
        end
        p = split(jx_readlines(f)[1]); out[k] = (parse(Float64, p[1]), parse(Float64, p[2]), String(p[4]))
    end
    out
end
"""(2 Dec 2026, keys clmaxgrad=dual, pdrgrad=dual) One request with derivative directions (jx_robust.jl): the outline (qx, qy) and
dX, dY (nodes x design variables) in the optimiser's node order, the request line `par`; returns (value, alpha, status, grad, gstat)."""
function jx_dual_request(qx, qy, dX, dY, par; timeout=2400.0)
    JXCOUNT[] += 1; id = JXRUN * "_" * lpad(JXCOUNT[], 5, '0')
    open(joinpath(JXDIR, "req_" * id * ".par"), "w") do io; println(io, par); end
    open(joinpath(JXDIR, "req_" * id * ".dir"), "w") do io
        for k in length(qx):-1:1; println(io, join([@sprintf("%.15e", v) for v in vcat(dX[k, :], dY[k, :])], " ")); end   # the .dat order
    end
    tmp = joinpath(JXDIR, "tmp_" * id * ".dat")
    open(tmp, "w") do io
        println(io, "OUTLINE_", id)
        for k in length(qx):-1:1; @printf(io, "%.12f %.12f\n", qx[k], qy[k]); end
    end
    mv(tmp, joinpath(JXDIR, "req_" * id * ".dat"))
    f = joinpath(JXDIR, "res_" * id * ".txt"); t0 = time()
    while !isfile(f)
        time() - t0 > timeout && error("the JXfoil workers did not answer request ", id, " within ", timeout, " s (see ", JXDIR, ")")
        sleep(0.5)
    end
    L = jx_readlines(f); p = split(L[1]); gl = length(L) >= 2 && startswith(L[2], "grad ") ? split(L[2]) : ["grad", "missing"]
    grad = gl[2] == "dual" ? parse.(Float64, gl[3:end]) : Float64[]
    (value=parse(Float64, p[1]), alpha=parse(Float64, p[2]), status=String(p[4]), grad=grad, gstat=String(gl[2]))
end
"(2 Dec 2026, key ctrl) Submit one request (outline, optional directions, request line) to the JXfoil workers; returns its id."
function jx_submit(qx, qy, par; dX=nothing, dY=nothing)
    JXCOUNT[] += 1; id = JXRUN * "_" * lpad(JXCOUNT[], 5, '0')
    open(joinpath(JXDIR, "req_" * id * ".par"), "w") do io; println(io, par); end
    if dX !== nothing
        open(joinpath(JXDIR, "req_" * id * ".dir"), "w") do io
            for k in length(qx):-1:1; println(io, join([@sprintf("%.15e", v) for v in vcat(dX[k, :], dY[k, :])], " ")); end
        end
    end
    tmp = joinpath(JXDIR, "tmp_" * id * ".dat")
    open(tmp, "w") do io
        println(io, "OUTLINE_", id)
        for k in length(qx):-1:1; @printf(io, "%.12f %.12f\n", qx[k], qy[k]); end
    end
    mv(tmp, joinpath(JXDIR, "req_" * id * ".dat")); id
end
"(2 Dec 2026, key ctrl) Wait for a request's result; returns its lines."
function jx_collect(id; timeout=2400.0)
    f = joinpath(JXDIR, "res_" * id * ".txt"); t0 = time()
    while !isfile(f)
        time() - t0 > timeout && error("the JXfoil workers did not answer request ", id, " within ", timeout, " s (see ", JXDIR, ")")
        sleep(0.3)
    end
    jx_readlines(f)
end
"(2 Dec 2026, key ctrl) The request line of control-power instance c (a NamedTuple of CTRL), with or without its gradient."
ctrl_par(c; grad=false) = string("sepd ", CTRL_RE, " ", CTRL_NCRIT, " ", c.cl, " ", CTRL_EPS, " ", CTRL_HINGE, " ", c.delta, " ", c.side, " ", CTRL_KIND, grad ? " grad" : "")
"(2 Dec 2026, key ctrl) Parse a sepd result: (value, alpha, status, gradient, gradient status)."
function ctrl_parse(lines)
    p = split(lines[1]); gl = length(lines) >= 2 && startswith(lines[2], "grad ") ? split(lines[2]) : ["grad", "missing"]
    (value=parse(Float64, p[1]), alpha=parse(Float64, p[2]), status=String(p[4]), grad=gl[2] == "dual" ? parse.(Float64, gl[3:end]) : Float64[], gstat=String(gl[2]))
end
"""(2 Dec 2026, key sep) The off-design separation sensor of each outline (px, py) by the JXfoil workers (jx_separation.jl, request
sepd): (value, incidence, status) each."""
function jx_sep(outlines; timeout=900.0)
    ids = String[]
    for (qx, qy) in outlines
        JXCOUNT[] += 1; id = JXRUN * "_" * lpad(JXCOUNT[], 5, '0'); push!(ids, id)
        open(joinpath(JXDIR, "req_" * id * ".par"), "w") do io; println(io, "sepd ", SEP_RE, " ", SEP_NCRIT, " ", SEP_CL, " ", SEP_EPS); end
        tmp = joinpath(JXDIR, "tmp_" * id * ".dat")
        open(tmp, "w") do io
            println(io, "OUTLINE_", id)
            for k in length(qx):-1:1; @printf(io, "%.12f %.12f\n", qx[k], qy[k]); end
        end
        mv(tmp, joinpath(JXDIR, "req_" * id * ".dat"))
    end
    t0 = time(); out = Vector{Tuple{Float64,Float64,String}}(undef, length(ids))
    for (k, id) in enumerate(ids)
        f = joinpath(JXDIR, "res_" * id * ".txt")
        while !isfile(f)
            time() - t0 > timeout && error("the JXfoil workers did not answer request ", id, " within ", timeout, " s (see ", JXDIR, ")")
            sleep(0.2)
        end
        p = split(jx_readlines(f)[1]); out[k] = (parse(Float64, p[1]), parse(Float64, p[2]), String(p[4]))
    end
    out
end
"The sweep of incidences round a known stall incidence."
stall_sweep(astall) = !isempty(CLMAX_WIN) ? (a0=CLMAX_WIN[1], a1=CLMAX_WIN[2]) :      # (1 Dec 2026) key clmaxwin: one fixed window
    isnan(astall) ? (a0=10.0, a1=22.0) : (a0=floor(astall) - 3.0, a1=floor(astall) + 2.0)

# ---- leading-edge stall (2 Dec 2026, development notes section 117; the user: "Add valarezo and implement the plan for leading edge stall
# sensitivity") ---------------------------------------------------------------------------------------------------------------------
"""The pressure-difference-rule lift (Valarezo and Chin 1994; jx_worker.jl pdr_of: the inviscid lift where Cp_TE - Cp_min reaches
dcrit) of each outline (px, py) by the JXfoil workers: (value, incidence, status) each."""
function jx_pdr(outlines; dcrit=PDR_DCP, a0=PDR_A0, a1=PDR_A1, da=PDR_DA, timeout=900.0)
    ids = String[]
    for (qx, qy) in outlines
        JXCOUNT[] += 1; id = JXRUN * "_" * lpad(JXCOUNT[], 5, '0'); push!(ids, id)
        open(joinpath(JXDIR, "req_" * id * ".par"), "w") do io; println(io, "pdr ", dcrit, " ", a0, " ", a1, " ", da); end
        tmp = joinpath(JXDIR, "tmp_" * id * ".dat")
        open(tmp, "w") do io
            println(io, "OUTLINE_", id)
            for k in length(qx):-1:1; @printf(io, "%.12f %.12f\n", qx[k], qy[k]); end
        end
        mv(tmp, joinpath(JXDIR, "req_" * id * ".dat"))
    end
    t0 = time(); out = Vector{Tuple{Float64,Float64,String}}(undef, length(ids))
    for (k, id) in enumerate(ids)
        f = joinpath(JXDIR, "res_" * id * ".txt")
        while !isfile(f)
            time() - t0 > timeout && error("the JXfoil workers did not answer request ", id, " within ", timeout, " s (see ", JXDIR, ")")
            sleep(0.2)
        end
        p = split(jx_readlines(f)[1]); out[k] = (parse(Float64, p[1]), parse(Float64, p[2]), String(p[4]))
    end
    out
end
"""The leading-edge sharpness parameter of USAF DATCOM and Gault (NACA TN 3963, 1957): the ordinate at 6 % chord minus that at 0.15 %,
in chord fractions, measured on the THICKNESS FORM (half the thickness, in the frame of the chord line from the leading edge to the
trailing-edge mid point), as DATCOM tabulates it by thickness form (NACA 4-digit: 0.26 t), so that camber and droop, which DATCOM
treats separately, do not enter. Leading edge: the vertex of the parabola through the smallest-x node and its two neighbours
(in the node index), so that the value moves smoothly when the smallest-x node changes. Nodes from the lower trailing edge round the
nose to the upper trailing edge."""
function le_sharpness(px, py; f1=0.0015, f2=0.06)
    k = argmin(px); n = length(px); (1 < k < n) || return NaN
    x1, x2, x3 = px[k-1], px[k], px[k+1]; y1, y2, y3 = py[k-1], py[k], py[k+1]
    c2 = (x1 - 2x2 + x3) / 2; c1 = (x3 - x1) / 2; t = c2 > 0 ? clamp(-c1 / (2c2), -1.0, 1.0) : 0.0
    xle = x2 + c1 * t + c2 * t^2; yle = y2 + (y3 - y1) / 2 * t + (y1 - 2y2 + y3) / 2 * t^2
    xte, yte = (px[1] + px[end]) / 2, (py[1] + py[end]) / 2; c = hypot(xte - xle, yte - yle); th = atan(yte - yle, xte - xle)
    X = ((px .- xle) .* cos(th) .+ (py .- yle) .* sin(th)) ./ c; Y = (-(px .- xle) .* sin(th) .+ (py .- yle) .* cos(th)) ./ c
    side(r) = (xs = vcat(0.0, X[r]); ys = vcat(0.0, Y[r]); p = sortperm(xs); (xs[p], ys[p]))
    xu, yu = side(k+1:n); xl, yl = side(k-1:-1:1)
    at(xs, ys, f) = (i = clamp(searchsortedlast(xs, f), 1, length(xs) - 1); w = (f - xs[i]) / (xs[i+1] - xs[i]); ys[i] + w * (ys[i+1] - ys[i]))
    ((at(xu, yu, f2) - at(xl, yl, f2)) - (at(xu, yu, f1) - at(xl, yl, f1))) / 2
end
"""Shape gradient of the maximum lift: one-sided differences of JXfoil's value along the smooth fields of unit normal pushes at a
few points of the contour (the nose, and stations on both surfaces), turned into a node gradient g (per unit surface length, on
those points) such that its product with each of the fields is the measured derivative. Returns g and the measured derivatives."""
function clmax_gradient(px, py, gr, base, astall; h=num("clmax_h", 2e-3))
    kle = argmin(gr.x); n = length(gr.x)
    pick(xs, upper) = [argmin([(upper ? m >= kle : m <= kle) ? abs(gr.x[m] - xt) : Inf for m in 1:n]) for xt in xs]
    pts = unique(vcat(kle, pick((0.03, 0.12, 0.30, 0.60), true), pick((0.03, 0.15, 0.50), false)))
    fields = map(pts) do m; dlt = zeros(n); dlt[m] = 1 / gr.ds[m]; f = smooth(dlt, gr); f ./ maximum(abs, f); end
    outs = [(qx = copy(px); qy = copy(py); qx[2:end-1] .+= h .* f .* gr.nx; qy[2:end-1] .+= h .* f .* gr.ny; (qx, qy)) for f in fields]
    sw = stall_sweep(astall); res = jx_clmax(outs; a0=sw.a0, a1=sw.a1)
    D = [(r[1] - base) / h for r in res]; good = findall(isfinite, D)
    A = [fields[k][pts[j]] for k in good, j in eachindex(pts)]                             # value of field k at point j
    c = pinv(A; rtol=1e-2) * D[good]
    g = zeros(n); for (j, m) in enumerate(pts); g[m] = c[j] / gr.ds[m]; end
    g, D, [gr.x[m] * (m >= kle ? 1 : -1) for m in pts]
end

# ---- the direction ----------------------------------------------------------------------------------------------------------------
"The combination of the constraint fields that takes d back onto the tangent of the held constraints."
function tangent_correction(d, dCs, gCs, ds)
    n = length(dCs); G = [sum(ds .* gCs[i] .* dCs[j]) for i in 1:n, j in 1:n]; r = [sum(ds .* gCs[i] .* d) for i in 1:n]
    gam = G \ r; sum(gam[k] .* dCs[k] for k in 1:n)
end
"""The step direction of the free mode at the outline (px, py) for the reduced gradient g, step size a: the smooth descent
direction with the chordwise position of the leading edge held and every ACTIVE lower bound held to first order (a bound is
active when it is reached within the tolerance and its multiplier is positive). `funcs`: the bounds on functionals of the flow
(name, value, b, g, margin). `cg`: the previous iteration's (names, g, gz, d) or nothing. Returns the unnormalised direction, the
held names, the bounds for the restoring pass, the offset that restores violated functional bounds, and the new cg record."""
function free_direction(px, py, gr, g, a, funcs, cg)
    n = length(gr.x)
    gc = zeros(n); kle = argmin(gr.x); gc[kle] = gr.nx[kle] / gr.ds[kle]
    thm = max_thickness(px, py); gt = thickness_gradient(thm, gr)
    dg = smooth(g, gr); dc = smooth(gc, gr); dT = smooth(gt, gr)
    # a bound counts as reached within a twentieth of the step size (the restoring pass lands a few 1e-7 above it); a station
    # bound that this step could reach (three step sizes away) is given to the restoring pass in advance
    # (floor of 3e-5 chord: at small steps a bound 2e-5 away was not seen, the step crossed it, the restoring pass undid the step
    # and the drag rose: run F, iteration 57)
    atol = max(3e-5, 0.05 * a); reach = max(atol, 3 * a)
    cons = Any[(kind=:tmax, f=NaN, g=gt, d=dT, b=TMIN, name="maximum thickness")]
    for fst in low_stations(px, py, atol)
        gs_ = thickness_gradient(thickness_at(px, py, fst), gr)
        push!(cons, (kind=:range, f=fst, g=gs_, d=smooth(gs_, gr), b=RANGE_B, name=ENVT > 0 ? @sprintf("envelope at x/c %.3f", fst) : @sprintf("thickness at x/c %.3f", fst)))
    end
    for s_ in STATIONS
        th_ = thickness_at(px, py, s_.x); th_.t <= s_.b + reach || continue
        gs_ = thickness_gradient(th_, gr); push!(cons, (kind=:station, f=s_.x, g=gs_, d=smooth(gs_, gr), b=s_.b, name=s_.name))
    end
    if AMIN > 0 && area_of(px, py) <= AMIN + reach
        ga_ = ones(n); push!(cons, (kind=:area, f=NaN, g=ga_, d=smooth(ga_, gr), b=AMIN, name="area"))
    end
    fs_, ts_ = range_values(px, py)
    names = ["chord"]; gs = [gc]; ds_ = [dc]
    for c in cons; bound_value(c, px, py, fs_, ts_) <= c.b + atol && (push!(names, c.name); push!(gs, c.g); push!(ds_, c.d)); end
    offset = zeros(n); vio = Any[]
    for fc in funcs
        dF = smooth(fc.g, gr)
        fc.value <= fc.b + fc.margin && (push!(names, fc.name); push!(gs, fc.g); push!(ds_, dF))
        fc.value < fc.b && !RESTJOINT && (offset .+= ((fc.b - fc.value) / sum(gr.ds .* fc.g .* dF)) .* dF)   # a first-order return to the bound
        fc.value < fc.b && RESTJOINT && push!(vio, (s=fc.b - fc.value, g=fc.g, d=dF))
    end
    if !isempty(vio)                                                                        # restjoint (6 Dec 2026): the joint return
        lam = [sum(gr.ds .* vi.g .* vj.d) for vi in vio, vj in vio] \ [v.s for v in vio]
        for (k, v) in enumerate(vio); offset .+= lam[k] .* v.d; end
    end
    if METHOD == "sqp"                                                                    # the quasi-Newton operator in place of the smoothing: the programme of opt_sqp.jl
        dg = sqp_apply(g, gr); ds_ = [sqp_apply(v, gr) for v in gs]
    end
    p, beta = constrained_direction_multi(dg, ds_, g, gs, gr.ds)
    for _ in 1:8                                                                            # a bound with a negative multiplier is left on its feasible side: released
        keep = [k for k in eachindex(names) if k == 1 || beta[k] > 0]
        length(keep) == length(names) && break
        names, gs, ds_ = names[keep], gs[keep], ds_[keep]; p, beta = constrained_direction_multi(dg, ds_, g, gs, gr.ds)
    end
    d = p; cgbeta = 0.0; gz = -sum(gr.ds .* g .* p)                                         # <g, z> with z the projected smooth gradient
    if METHOD == "cg" && cg !== nothing && cg.names == names && cg.gz > 0
        # Polak-Ribiere with the smooth projected gradient as the preconditioned one; restarted when the held set changes
        cgbeta = max(0.0, -sum(gr.ds .* (g .- cg.g) .* p) / cg.gz)
        if cgbeta > 0
            dd = p .+ cgbeta .* cg.d; dd = dd .- tangent_correction(dd, ds_, gs, gr.ds)
            sum(gr.ds .* g .* dd) < 0 ? (d = dd) : (cgbeta = 0.0)
        end
    end
    (d=d, names=names, cons=cons, offset=offset, cg=(names=copy(names), g=copy(g), gz=gz, d=copy(d)), cgbeta=cgbeta, thm=thm)
end
