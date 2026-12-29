# =====================================================================================================================
# elements.jl -- THE FLOW ROUND SEVERAL ELEMENTS: start, loads of each, sweep of angles (29 Dec 2026; for a HybridBlocks mesh).
#
# THE START. One vortex inside every element. The projection is linear in their circulations, so one projection without any and one for each
# give the flow for all; the circulations make the flow leave every trailing edge with the same velocity on both sides (least squares over a
# few pairs of cells behind each edge), as lifting_circulation does for one section. The far field carries their sum.
#
# THE SWEEP. The first angle starts there, every further one from the flow before. A new angle changes the far field only, and with it the
# whole flow at once: with the small first pseudo-step of a cold start (SteadyOptions.ramp0) that jolt is refused, with the full step it is not
# (measured 29 Dec 2026: a flap from 5.3 to 10.4 degrees in 266 steps and 136 s, the same loads to all digits as from a cold start).
# =====================================================================================================================
"What the start needs of an element: the pairs of cells behind its trailing edge (one edge height or more downstream), a point inside it, its wall cells."
function element_parts(b::HybridBlocks; nk::Integer=4)
    co = 0; out = NamedTuple[]
    for c in b.c
        NIW, NIF, NJ = c.NIW, c.NIF, c.NJ; X, Y = c.X, c.Y; f = NIW+1:NIW+NIF+1
        up(n) = co + (NIW + NIF + n - 1)*NJ + 1; lo(n) = co + (NIW - n)*NJ + 1
        h = hypot(X[f[end], 1] - X[f[1], 1], Y[f[end], 1] - Y[f[1], 1]); xb = (X[f[1], 1] + X[f[end], 1])/2; yb = (Y[f[1], 1] + Y[f[end], 1])/2
        n0 = something(findfirst(n -> hypot(X[NIW+NIF+1+n, 1] - xb, Y[NIW+NIF+1+n, 1] - yb) >= h, 1:NIW-nk+1), 1)
        gap(p) = minimum(hypot(X[i, 1] - p[1], Y[i, 1] - p[2]) for i in f)
        cand = [((X[f[i], 1] + X[f[end+1-j], 1])/2, (Y[f[i], 1] + Y[f[end+1-j], 1])/2) for i in 1:4:NIF÷2, j in 1:4:NIF÷2]
        inside(p) = (s = false; for i in f; k = i == f[end] ? f[1] : i + 1; y1, y2 = Y[i, 1], Y[k, 1]
                         (y1 > p[2]) != (y2 > p[2]) && p[1] < X[i, 1] + (p[2] - y1)/(y2 - y1)*(X[k, 1] - X[i, 1]) && (s = !s); end; s)
        cand = filter(inside, vec(cand)); isempty(cand) && throw(ArgumentError("element_parts: no point found inside an element"))
        push!(out, (pairs=[(up(n), lo(n)) for n in n0:min(n0+nk-1, NIW)], centre=cand[argmax(gap.(cand))], cells=co+1:co+c.NI*NJ+c.NIs*c.NS, chord=maximum(X[f, 1]) - minimum(X[f, 1])))
        co += c.NI*NJ + c.NIs*c.NS
    end
    out
end

"""
    elements_start!(st, mesh, elements, bc, cfg, fs; work) -> circulations

The state set to the potential flow that leaves every trailing edge smoothly; the far field is left at the sum of the circulations.
"""
function elements_start!(st::PBState, m::PBMesh, el, bc::BCSet, cfg, fs::FreeStream; work)
    n = length(el); Ux, Uy = uinf(fs)
    function start!(s, G)
        set_farfield!(bc, m, fs, sum(G); backend=cfg.backend)
        init_state!(s, m, function (x, y)
            u = Ux; v = Uy; for k in 1:n; d = point_vortex_velocity(x, y, G[k], el[k].centre...); u += d[1]; v += d[2]; end; (u, v, fs.p_inf)
        end; backend=cfg.backend)
        turb_on(cfg) && init_turbulence!(s, m, bc, cfg; work); project_start!(s, m, bc, cfg; work)
    end
    pr = reduce(vcat, [e.pairs for e in el]); w = reduce(vcat, [fill(1/length(e.pairs), length(e.pairs)) for e in el])
    function jumps(G); start!(st, G); u = _host(lev(st.ux, 1)); v = _host(lev(st.uy, 1)); [[(u[a] - u[b]) for (a, b) in pr]; [(v[a] - v[b]) for (a, b) in pr]]; end
    d0 = jumps(zeros(n)); D = reduce(hcat, [jumps([Float64(k == q) for q in 1:n]) .- d0 for k in 1:n]); W = Diagonal([w; w])
    G = -((D'*W*D) \ (D'*W*d0)); start!(st, G); G
end

"The part of every element in the loads (after airfoil_loads!): CL, CD, its pressure part CDp, and CM about the same point as the whole."
function element_loads(lw::LoadsWork, m::PBMesh, el, fs::FreeStream)
    n = lw.nwall; o = _host(m.bown)[_host(lw.walls)[1:n]]; px, py, vx, vy, mp, mv = (_host(f)[1:n] for f in (lw.fpx, lw.fpy, lw.fvx, lw.fvy, lw.mp, lw.mv))
    q = qinf(fs)*fs.chord; c = cosd(fs.alpha); s = sind(fs.alpha)
    map(el) do e
        i = findall(in(e.cells), o); X = sum(px[i])/q; Y = sum(py[i])/q; V = sum(vx[i])/q; Z = sum(vy[i])/q
        (CL=(Y + Z)*c - (X + V)*s, CD=(X + V)*c + (Y + Z)*s, CDp=X*c + Y*s, CM=-(sum(mp[i]) + sum(mv[i]))/(q*fs.chord))
    end
end

"""
    elements_sweep(blocks::HybridBlocks, knobs, angles; backend=CPU(), chord=1.0, xref=0.25, yref=0.0, opt=SteadyOptions(), on_step, on_point) -> Vector of NamedTuples

The steady flow round several elements at each of the `angles` (degrees), in their order. `knobs`: from read_knobs (PB_MARCH=steady,
PB_TURBULENCE=sst or sa; PB_WALL_CAP seconds and PB_MAX_STEPS steps for each angle; PB_ALPHA is not read). Each point: alpha, outcome (:STEADY, ...),
reason, refusal, start (:potential or :previous), nstep, linear (iterations), wall (s), loads, elements (element_loads) and G. An angle whose march is
refused or diverges from the flow before is begun again from the potential flow. When that fails too, its point has the outcome :NOT_REACHED and the
loads of the start, which mean nothing, and the next angle starts from the last flow that did not fail.
`on_step(angle, step record, ledger)` after every step; `on_point(point, (; mesh, state, lw, fs, cfg))` after every angle that did not fail, to write files
from the state. Lengths are in units of the outlines, so PB_RE is the Reynolds number of the length 1, also with another `chord` in the coefficients.
"""
function elements_sweep(b::HybridBlocks, k::AbstractDict, angles; backend=CPU(), chord::Real=1.0, xref::Real=0.25, yref::Real=0.0, opt::SteadyOptions=SteadyOptions(), on_step=nothing, on_point=nothing)
    isempty(angles) && throw(ArgumentError("elements_sweep: no angle given"))
    get(k, "PB_MARCH", :time) === :steady || throw(ArgumentError("elements_sweep: PB_MARCH=steady only"))
    cfg = freeair_config(k; backend); turb_on(cfg) || throw(ArgumentError("elements_sweep: a turbulence model is needed (PB_TURBULENCE=sst or sa)"))
    m = to_backend(backend, build_faces(b)); el = element_parts(b); out = NamedTuple[]; snap = nothing
    full = SteadyOptions(; (f => getfield(opt, f) for f in fieldnames(SteadyOptions))..., ramp0=1.0)      # a continued flow begins with the full step: a small one answers the jolt of the new far field too hard
    for al in Float64.(collect(angles))
        fs = FreeStream(; alpha=al, chord=Float64(chord), xref=Float64(xref), yref=Float64(yref)); bc = freeair_bcset(m, fs; backend)
        a = _first_that_holds(snap === nothing ? (:potential,) : (:previous, :potential)) do start
            t0 = time(); w = pbwork(m, bc, cfg); st = allocate_state(m; backend); G = sum(elements_start!(st, m, el, bc, cfg, fs; work=w))      # also before a continued flow: the pressure hierarchy is then always made from this one
            start === :previous && (_steady_restore!(st, snap[1]); G = snap[2]; set_farfield!(bc, m, fs, G; backend))
            pv = PointVortex(; relax=k["PB_VORTEX_RELAX"], every=k["PB_VORTEX_EVERY"], G); its = Ref(0)
            r = freeair_steady!(st, m, bc, cfg, fs; opt=start === :previous ? full : opt, wall_cap=k["PB_WALL_CAP"], max_steps=k["PB_MAX_STEPS"], vortex=pv, work=w,
                                steady_tol=k["PB_STEADY_TOL"], turb_steady_tol=k["PB_TURB_STEADY_TOL"], on_step=(s, rec, led) -> (its[] += rec.linear_its; on_step === nothing || on_step(al, rec, led)))
            failed = r.outcome === :NOT_REACHED || r.nstep == 0                       # a march that diverged ends with the state it began with
            (; failed, st, r.lw, point=(; alpha=al, r.outcome, r.reason, r.refusal, start, r.nstep, linear=its[], wall=time() - t0, r.loads, elements=element_loads(r.lw, m, el, fs), G=pv.G))
        end
        push!(out, a.point); a.failed && continue
        snap = _steady_snapshot(a.st, a.point.G); on_point === nothing || on_point(a.point, (; mesh=m, state=a.st, a.lw, fs, cfg))
    end
    out
end
"The march from the first of the `starts` that does not fail; when all fail, the last one."
function _first_that_holds(march, starts)
    a = march(first(starts)); for s in Base.tail(starts); a.failed || break; a = march(s); end
    a
end
