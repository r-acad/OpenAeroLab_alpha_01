# Derivatives of a converged viscous solution (2 Dec 2026; dual_support.jl explains the machinery). The solution of the viscous
# Newton system R(U; x) = 0 moves with the geometry x as dU/dx = -R_U^{-1} R_x. Rather than run a whole viscous solve on duals,
# the converged plain solution is restarted on duals: the geometry (paneling, inviscid solution, topology, wake, DIJ) is rebuilt
# from the dual airfoil, the converged BL state is promoted to duals (values unchanged, derivative parts zero), and the same Newton
# step (SETBL, BLSOLV, UPDATE, STMOVE of _viscal_solve; no MRCHDU, no transition recheck, BLSOLV without the VACCEL drops, so the
# step is exact) is repeated until the derivative parts stop changing. The derivative
# parts converge to dU/dx, in all the dual's directions at once. Away from switch points (the transition station, the stagnation
# panel, the limiters) these are the derivatives of the converged solution.
# (2 Jan 2027) The restart runs in double precision (JXfoilDoubleTag) although the plain solution comes from XFOIL's single precision. In a copy of the package
# wholly in double precision the derivatives agree with central differences to 0.001 %, and these here with that copy's. The step carries the values too from the
# single-precision solution to the double-precision one: the lift returned with the derivatives differs from the plain solve's by up to 2.2e-4, the skin friction at
# the nose by up to 4 %. With derivatives by incidence alone the section stays in plain numbers and its part of the work in single precision (2e-5 of the derivative).

"A copy of the plain BL state with every number promoted to duals (values unchanged, derivative parts zero)."
function _dual_viscal_state(s::ViscalBLState, ::Type{D32}, ::Type{D64}) where {D32<:Real,D64<:Real}
    return ViscalBLState(copy(s.nbl), copy(s.iblte), copy(s.itran),
        D32.(s.uedg), D32.(s.thet), D32.(s.dstr), D32.(s.ctau), D32.(s.mass), D32.(s.xssi), D32.(s.uinv), D32.(s.vti),
        copy(s.ipan), copy(s.isys), s.nsys, D64(s.cl), D32.(s.wgap), D32.(s.trip))
end

"The dual state with its derivative parts under the tag Tg."
function _retag(::Type{Tg}, s::ViscalBLState) where {Tg}
    r(x) = _retag.(Tg, x)
    return ViscalBLState(s.nbl, s.iblte, s.itran, r(s.uedg), r(s.thet), r(s.dstr), r(s.ctau), r(s.mass), r(s.xssi), r(s.uinv), r(s.vti),
        s.ipan, s.isys, s.nsys, _retag(Tg, s.cl), r(s.wgap), r(s.trip))
end

"The number v (a plain value) carrying the derivative parts of the dual d."
_with_value(v::Real, d::_Dual{Tg,V,N}) where {Tg,V,N} = _Dual{Tg,V,N}(V(v), ForwardDiff.partials(d))

"The largest derivative part of the BL unknowns (for the restart's convergence test)."
function _state_partials(s::ViscalBLState)
    P = Float64[]
    for M in (s.uedg, s.thet, s.dstr, s.ctau), x in M
        append!(P, Float64.(ForwardDiff.partials(x).values))
    end
    return P
end

"(2 Jan 2027) Does the flow turn turbulent where this state says so? The Newton step keeps the station of transition; a restart can settle with one in whose interval no transition takes place, close in lift to the right answer and with quite other derivatives. Laminar to the edge: true."
function _transition_in_place(s::ViscalBLState, flow::BLFlowParams, ncrit::Real, given = nothing)
    v(x) = jx_value.(x)
    p = ViscalBLState(s.nbl, s.iblte, s.itran, v(s.uedg), v(s.thet), v(s.dstr), v(s.ctau), v(s.mass), v(s.xssi), v(s.uinv), v(s.vti), s.ipan, s.isys, s.nsys, jx_value(s.cl), v(s.wgap), v(s.trip))
    return all((1, 2)) do is
        k = p.itran[is]; e = p.iblte[is]
        if given !== nothing                                # and where the given answer has it, to one station
            xt = (is == 1 ? given.upper : given.lower).transition_x
            abs((isfinite(xt) ? min(e, 2 + count(<(xt), view(p.xssi, 2:e, is))) : e) - min(k, e)) <= 1 || return false
        end
        (k >= e || k <= 2) && return true
        return p.xssi[k - 1, is] <= _viscal_transition_xsi(p, is; flow = flow, ncrit = float(ncrit)) <= p.xssi[k, is]      # NaN: none there
    end
end

"One kind of derivative at a time: two with different tags, or one inside the other, would be added together in the tag that the restart uses."
function _one_derivative(types...)
    D = filter(T -> T <: _Dual, collect(Any, types)); tag(::Type{<:_Dual{Tg}}) where {Tg} = Tg
    any(T -> ForwardDiff.valtype(T) <: _Dual, D) && throw(ArgumentError("viscal_derivatives gives first derivatives only; a derivative inside another one is not possible"))
    length(unique(tag.(D))) > 1 && throw(ArgumentError("viscal_derivatives: section and incidence carry derivatives of two different kinds (ForwardDiff tags). Take all directions at once, with dual_airfoil and dual_scalar or one ForwardDiff.gradient"))
    return nothing
end

"""
    viscal_derivatives(afd, alpha, result; reynolds, ncrit=9.0, ...) -> NamedTuple

Derivatives of the viscous lift and moment of a converged solution `result` (a CoupledCaseResult of solve_coupled_case_viscal or
solve_coupled_polar_viscal for the airfoil's values at the incidence's value) in the directions carried by the dual airfoil `afd`
(dual_airfoil) and/or the dual incidence `alpha` (dual_scalar). The plain solution is first re-solved from `result` as the solver's
own continuation seed, or from rest (to recover its converged BL state); it must reproduce result.cl within `cl_match_tol`, with the
transition of both sides inside the interval where the state has it and within one station of the given solution's. Otherwise status = :resolve_mismatch and no derivative.
Returns (cl, cm: duals; converged::Bool; cl_mismatch: |re-solve C_L - result.cl|, with the step from single to double precision, 1e-5 to 4e-4; iterations: derivative iterations;
change: the last relative change of the derivative parts; status::Symbol; state: the converged dual BL state and flow: its
flow parameters, from which any other functional of the solution takes its derivatives, e.g. viscal_side_cf).
"""
function viscal_derivatives(
    afd::Airfoil,
    alpha::Real,
    result;
    reynolds::Real,
    ncrit::Real = 9.0,
    model::BLModelParams = BLModelParams(),
    viscal_max_iter::Integer = 80,
    viscal_tol::Real = 1.0e-4,
    deriv_max_iter::Integer = 60,
    deriv_tol::Real = 1.0e-5,
    cl_match_tol::Real = 2.0e-3,
    xtr_top::Real = 1.0,   # (7 Dec 2026) forced transition, as in the solve that gave `result`
    xtr_bot::Real = 1.0,
    mach::Real = 0.0,      # the Mach number of the solve that gave `result`
)
    _isdual(eltype(afd.x)) || _isdual(alpha) || throw(ArgumentError("viscal_derivatives: neither the airfoil nor the incidence carries derivatives"))
    _one_derivative(eltype(afd.x), eltype(afd.y), typeof(alpha))
    Given = _ptype(Float64, _ntype(afd.x, alpha)); tag(::Type{<:_Dual{Tg}}) where {Tg} = Tg
    af = Airfoil(afd.name, jx_value(afd.x), jx_value(afd.y)); a0 = Float64(jx_value(alpha))
    re = float(reynolds); nc = float(ncrit)
    fail(st, mis=NaN) = (cl = Given(NaN), cm = Given(NaN), converged = false, cl_mismatch = mis, iterations = 0, change = NaN, status = st,
                         state = nothing, flow = nothing)
    afd = Airfoil(afd.name, _retag.(JXfoilDoubleTag, afd.x), _retag.(JXfoilDoubleTag, afd.y)); alpha = _retag(JXfoilDoubleTag, alpha)
    D64 = _ptype(Float64, _ntype(afd.x, alpha)); D32 = _ptype(Float32, D64)               # the same type: see JXfoilDoubleTag

    # 1. the plain setup at this incidence, as _solve_coupled_case_viscal_impl
    inv = solve_inviscid_case(af, a0; mach = mach)
    flowp = _viscal_trip_flow(_xfoil_bl_flow_params(re; minf = mach, model = model, hvrat = mach > 0 ? XFOIL_HVRAT : model.hvrat), re, model, xtr_top, xtr_bot)
    topo = _xfoil_bl_topology_f32(inv)
    upper_init, lower_init, wake_init, wake_trace = _mrchue_initial_march_with_wake(inv, topo; flow = flowp, model = model, ncrit = nc)
    dij = _qdcalc_full(inv, wake_trace, model.edge_wake)

    # 2. the plain re-solve from `result` as continuation seed (the impl's seeded start), keeping the converged state
    seed_case = _validated_continuation_seed(result,
        SurfaceStations(:upper, upper_init.x, upper_init.xc, upper_init.ue),
        SurfaceStations(:lower, lower_init.x, lower_init.xc, lower_init.ue))
    isnothing(seed_case) && return fail(:seed_rejected)
    seed_upper, seed_lower = _continuation_seed_pair(seed_case, upper_init, lower_init; flow = flowp, model = model)
    march(seed) = _march_surface(_surface_stations(seed); flow = flowp, model = model, ncrit = nc, tol = 1.0e-6, max_iter = 20,
        seed = seed, preserve_seed_transition = true, solve_similarity_station = true)
    sref = Ref{Any}(nothing); mis = Inf
    # the primary exact branch first, then the transition-rechecked one; (2 Jan 2027) if neither restart finds the answer again, the same from rest, as the plain solve starts
    for (rest, recheck) in ((false, false), (false, true), (true, false), (true, true))
        r = Ref{Any}(nothing)
        viscal = _viscal_solve(inv, topo, dij, rest ? upper_init : march(seed_upper), rest ? lower_init : march(seed_lower); flow = flowp, model = model, ncrit = nc,
            max_iter = Int(viscal_max_iter), tol = Float64(viscal_tol), wake_trace = wake_trace, wake_march = wake_init,
            transition_recheck = recheck, state_ref = r)
        m = abs(viscal.cl - result.cl)
        if viscal.converged && m < mis && _transition_in_place(r[], flowp, nc, result)
            mis = m; sref = r
        end
        mis <= cl_match_tol && break
    end
    (isnothing(sref[]) || mis > cl_match_tol) && return fail(:resolve_mismatch, mis)

    # 3. the geometry on duals
    inv_d = solve_inviscid_case(afd, alpha; mach = mach)
    topo_d = _xfoil_bl_topology_f32(inv_d)
    wake_d = _wake_station_trace(inv_d)
    dij_d = _qdcalc_full(inv_d, wake_d, model.edge_wake)
    ante_d = _tofp(Float32, _te_gap_geometry(inv_d).ante)

    # 4. the converged state on duals; the geometry-dependent parts take their derivatives from the dual geometry
    st = _dual_viscal_state(sref[], D32, D64)
    if flowp.xstrip_top < 1 || flowp.xstrip_bot < 1          # the strips stay at their x/c: their arcs move with the shape
        arcs_d = _viscal_trip_arcs(inv_d, flowp)
        for is in 1:2
            st.trip[is] = _with_value(jx_value(st.trip[is]), D32(arcs_d[is]))
        end
    end
    _viscal_uicalc!(st, inv_d)
    nw = length(wake_d.xw)
    for iw in 1:nw                                         # as _viscal_solve
        ibl = st.iblte[2] + iw
        ibl <= st.nbl[2] && (st.uinv[ibl, 2] = max(abs(_tofp(Float64, wake_d.qinv[iw])), 1e-7))
    end
    _viscal_qvfue_gamqv_stmove!(st, inv_d, topo_d)         # surface arc coordinates from the dual stagnation point
    wxi = zeros(D64, nw)                                   # the wake's arc offsets from the dual wake trace (as _init_viscal_state)
    for iw in 2:nw
        wxi[iw] = wxi[iw - 1] + hypot(_tofp(Float64, wake_d.xw[iw] - wake_d.xw[iw - 1]), _tofp(Float64, wake_d.yw[iw] - wake_d.yw[iw - 1]))
    end
    wgap_d = wake_d.cache !== nothing ? _wake_gap_profile(wake_d.cache, wxi) : zeros(D64, nw)
    for iw in 1:nw
        for (is, ite) in ((2, st.iblte[2]), (1, st.iblte[1]))
            ibl = ite + iw
            ibl <= size(st.xssi, 1) && (st.xssi[ibl, is] = _with_value(jx_value(st.xssi[ibl, is]), st.xssi[ite, is] + D32(wxi[iw])))
        end
        iw <= length(st.wgap) && (st.wgap[iw] = _with_value(jx_value(st.wgap[iw]), D32(wgap_d[iw])))
    end

    # 5. the Newton step on duals until the derivative parts settle
    fl32 = BLFlowF32(XFT(0), XFT(flowp.qinfbl), XFT(flowp.tkbl), XFT(flowp.tkbl_ms), XFT(flowp.rstbl), XFT(flowp.rstbl_ms),
        XFT(flowp.hstinv), XFT(flowp.hstinv_ms), XFT(flowp.reybl), XFT(flowp.reybl_ms), XFT(flowp.reybl_re),
        XFT(1.4), XFT(flowp.gm1bl), XFT(flowp.hvrat), XFT(1), XFT(1e6), XFT(nc), Int32(0))
    par32 = BLParF32(model)
    sspan = 0.0
    for i in 2:length(inv.xnode)
        sspan += sqrt((inv.xnode[i] - inv.xnode[i-1])^2 + (inv.ynode[i] - inv.ynode[i-1])^2)
    end
    qvis_of(s) = (q = copy(inv_d.qnode);
        for is in 1:2, ibl in 2:s.iblte[is]
            i = s.ipan[ibl, is]; (1 <= i <= length(q)) && (q[i] = _tofp(Float64, s.vti[ibl, is] * s.uedg[ibl, is]))
        end; q)
    P0 = _state_partials(st); change = Inf; iters = 0
    for it in 1:Int(deriv_max_iter)
        topo_it = _xfoil_bl_topology_f32(inv_d; q = qvis_of(st))
        va, vb, vm, vdel, vz = xbl_setbl!(st, dij_d, fl32, par32, ante_d; topo = topo_it, skip_mrchdu = true)
        ivte1 = st.isys[st.iblte[1], 1]
        nwake = st.nbl[2] - st.iblte[2]
        ivz = nwake > 0 ? st.isys[st.iblte[2] + 1, 2] : -1
        _viscal_blsolv!(va, vb, vm, vdel, vz, st.nsys, ivte1, ivz; sspan = sspan, vaccel_value = 0.0)
        vd = Array{D64,3}(undef, 3, 2, st.nsys)
        for iv in 1:st.nsys, k in 1:3, c in 1:2
            v = _tofp(Float64, vdel[k, c, iv]); vd[k, c, iv] = isfinite(v) ? v : zero(D64)
        end
        _viscal_update!(st, vd, dij_d, inv_d, alpha; flow = flowp)
        _viscal_qvfue_gamqv_stmove!(st, inv_d, topo_d)
        P1 = _state_partials(st); iters = it
        change = maximum(abs.(P1 .- P0); init = 0.0) / max(maximum(abs.(P1); init = 0.0), 1.0e-30)
        P0 = P1
        it >= 2 && change < deriv_tol && break
    end

    # 6. lift and moment from the viscous edge velocities, as build_viscal_result
    cl, cm, _ = _clcalc_from_surface_speed(inv_d.xnode, inv_d.ynode, qvis_of(st), alpha;
        xref = 0.25, yref = 0.0, qinf = Float64(flowp.qinfbl), minf = Float64(flowp.minf))
    mis = max(mis, abs(jx_value(cl) - result.cl)); (mis > cl_match_tol || !_transition_in_place(st, flowp, nc, result)) && return fail(:resolve_mismatch, mis)      # the steps on duals move the plain values too
    back(x) = _retag(tag(Given), x)
    return (cl = back(cl), cm = back(cm), converged = change < deriv_tol, cl_mismatch = mis, iterations = iters, change = change,
            status = change < deriv_tol ? :converged : :derivatives_not_settled, state = back(st), flow = flowp)
end

"""
    viscal_side_cf(state, is; flow, model=BLModelParams()) -> (xi, cf)

Arc length from the stagnation point and skin-friction coefficient at the surface stations of side `is` (1 upper, 2 lower) of a
VISCAL boundary-layer state, by the same closure as the solver's result export (_viscal_to_surface). Generic: on the dual state of
viscal_derivatives both carry derivatives.
"""
function viscal_side_cf(state::ViscalBLState, is::Int; flow::BLFlowParams, model::BLModelParams = BLModelParams())
    n = state.iblte[is] - 1
    xi = [state.xssi[k + 1, is] for k in 1:n]
    cf = map(1:n) do k
        mode = _viscal_station_mode(state, k + 1, is)
        ityp = mode == :laminar || mode == :similarity ? :laminar : mode == :wake ? :wake : :turbulent
        blsecondary_state(_viscal_get_primary(state, k + 1, is), ityp; flow = flow, model = model).cf
    end
    return xi, cf
end
