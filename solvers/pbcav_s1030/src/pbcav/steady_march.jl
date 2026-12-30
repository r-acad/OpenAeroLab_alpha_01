# =====================================================================================================================
# steady_march.jl -- THE STEADY MODE of the free-air run (23 Dec 2026; opt-in; from the private prototype of 13 Nov 2026).
#
# The time march (pimple.jl, pbcav_march!) follows a physical time with one global step and closes every step to the final
# steady tolerances through many outer iterations. A steady state needs neither. Here:
#   * one coupled (u, v, p) solve per pseudo-step, to a goal RELATIVE to the current steady residual (inexact Newton);
#   * a per-cell pseudo-time for momentum (assemble_momentum.jl, _k_mom_cell_local!): Ec a convective ratio, Ev a viscous one;
#   * continuity and k-omega each with its own step (dt_continuity, dt_turb);
#   * Anderson acceleration of the whole step, on the device, once the turbulence field has formed;
#   * a start from the coarsened mesh's solution (steady_coarse_start!);
#   * behind a blunt edge or a flap, a least step long enough to damp the shedding (bluff_height, `shed`).
# Nothing here enters the converged equations: the pseudo-time terms vanish at a steady state.
#
# THE STOP IS THE TIME MARCH'S. When the steady residuals and the circulation meet the registered tolerances the run is not
# yet accepted: the pseudo-steps close continuity only to theta_tol/dt_continuity. The march then takes CLOSING steps with the
# caller's own continuity step and theta_tol, and reports :STEADY only if the same tolerances hold after them.
#
# Space dimension: the formulas are per cell and per face (no line, column or C-mesh assumption outside coarsen_blocks and
# prolong_state!, which work in a block's index space), so they carry over to a spanwise third direction.
# =====================================================================================================================

"""
    SteadyOptions

Settings of the steady mode.
* shed: the least momentum step, in units of the height of the base or flap over U (it grows with the ratios by ramp0 and growth). Behind
  a blunt edge the cells are so small that the ratios alone follow the vortex shedding in time, which grows until the march diverges; an
  implicit step of about a quarter of that height damps it (measured 23 Dec 2026: 0.3 converges, 1 costs far more linear work on a fine
  mesh, 0 diverges). A closed trailing edge has no such floor.
* ec0, ec, ev, dtmax: the momentum's convective pseudo-time ratio while the turbulence field forms (ec0; a large one diverges there at
  high lift) and after the acceleration has started (ec, reached by the factor ec_growth per step), its viscous ratio and largest step;
  ramp0, growth: both ratios start at ramp0 times their value and grow by `growth` per accepted step that took at most grow_outer
  solves (halved by a refused attempt).
* cpl_eta, cpl_abs, cpl_maxit: a coupled solve ends when its residual has fallen by the factor cpl_eta or to cpl_abs. The first holds in the early steps:
  with the absolute goal alone they took 100 to 200 iterations each, and on a small mesh a third of the start's work went into solves that hit the limit.
* forcing: a step's linear goal over the current steady residual; accept: the step is accepted at accept x that goal.
* visc_newton: the share of d mu_t/dS that the coupled matrix carries where the SST limiter acts (linsolve_coupled.jl), from the step at
  which the acceleration is on and k and omega are within turb_formed times their tolerance: with mu_t frozen in the matrix the tail
  behind a flap takes hundreds of steps, with it tens; while the field forms it does harm. The acceleration's window starts again
  there, and a step's acceptance forms mu_t from its own velocity (turb_mut = :iterate; with the old mu_t it would refuse good steps).
* theta_tol, theta_ref: a step's continuity goal, falling in proportion to the steady residual below theta_ref (a fixed goal puts a
  floor under the residual); dt_continuity, dt_turb: the steps of continuity and of k and omega.
* anderson: the window of the acceleration (0: none), emptied when a step's change exceeds anderson_reset times the smallest in it. It
  starts when the k and omega steady residuals have fallen to anderson_start: while the turbulence field forms it does harm. anderson_stall: it is also
  emptied when the largest residual over its tolerance has not halved in so many accelerated steps (0: never). A full window can stay stuck there: a
  zero-lift point took 518 steps with omega alone above its tolerance from step 100 on, and 200 with 25 here, at the same loads (24 Dec 2026).
* turb_relax0, turb_relax_low, turb_stall: the k-omega update's relaxation before that; it falls to turb_relax_low once the residual has
  not dropped by a tenth in turb_stall steps (full updates can end in a two-step cycle on a coarse mesh). turb_relax: afterwards.
* blowup, blowup_ref, max_restarts: when the steady residual exceeds blowup times the largest of the start's, the first step's and
  blowup_ref (rho U^2/c), the march has diverged: it goes back to its start state with half of ec0 and ec, at most max_restarts times (then
  :NOT_REACHED, :diverged). A potential start has a residual above 10; a continued run may start at 1e-6, from which the first,
  unaccelerated steps rise by a hundred times and more without harm (behind a flap; review of 23 Dec 2026): hence blowup_ref.
* tr_every: with a predicted transition (PBConfig.sst_ncrit, transition.jl) the stations are read from the surface pressure (and the wall friction, sst_ncrit_friction) every so many accepted steps, at
  the start (unless the coarsened mesh handed them on), at the tolerances and at the end. A move empties the acceleration's window. Once the tolerances have
  been met only the readings there move the stations: the flow answers a move late, and a reading before that is not yet the station's own.
* tr_hold: the march no longer gets on when its largest residual over its tolerance has not halved in so many steps since a station last moved. Of 406 stored runs with
  a predicted transition 393 settled; 99 % of them never stood still for longer than 270 steps, those with 12 moves or more never for 200, and half of the 13 others for more than 640. Then
  stations left far from their readings go on (go_on!; 0: never): with no moves left, or once the flow was at rest (2 of 912 stored runs that settled stood still for 200 steps after that).
* tr_trial: with load_tol (a coarse start) a march that has come to its end with a station left so far keeps this end and tries the friction from there: for at most so many steps, and
  until it comes to an end with its stations near their readings. A trial that does not, or that diverges, brings the kept end back as if it had not been (0: no trial).
* tr_rest: a converged flow whose stations stand near their readings (TRANSITION_FAR) but not yet near enough is kept before they move on, the nearest of them all. When the steps
  or the time run out with the flow under way to the next one, the march goes back to it, moves the stations no more and ends there with the closing steps, for which so many
  steps and a quarter of the wall cap are given beyond the limit. A march that has kept such a flow and is closing already when it runs out gets them where it is, unless the kept
  flow was nearer, and goes back only if they do not suffice. The transition record names the step of the flow that the end rests on when its stations were to move on
  (Transition.back). (0: a march that runs out ends as it stands, as one without such a flow does.)
* tr_wait: it goes back to that flow as well when it does not get on to the next one: after so many steps in which the largest residual over its tolerance has not halved, no station
  has moved, the friction has not been taken up and no cells have been held (sep_hold); where less than the closing steps are left, it is given them as above. Longer than a march
  that settles stands still: a NACA 2412 with its control 10 degrees down did so for 287 steps on its way, and then settled with 1.7 % more drag than at the rest before
  (30 Dec 2026). (0: only when these are used up.)
* sep_hold: with the separation correction (PBConfig.sst_separation) mu_t jumps by 11 % where the correction starts to act, and a cell at the edge can jump back and
  forth for ever while the loads stand still. When the largest residual over its tolerance has not halved in so many accelerated steps and CL and CD have varied by less than
  SEP_HOLD_STILL over load_window steps, it is held in which cells the correction acts (separation_hold!; 0: never), until a transition station moves or the march goes back to its start. The result says
  from which step, and for how many cells the final flow asks for the other decision (steady.held, steady.misfits).
* closing: least number of closing steps; load_tol > 0: also stop, as :SETTLED (never :STEADY), when CL and CD vary by less than
  load_tol (relative) over load_window steps.
"""
Base.@kwdef struct SteadyOptions
    ec0::Float64 = 5.0
    ec::Float64 = 20.0
    ec_growth::Float64 = 1.2
    ev::Float64 = 1e3
    dtmax::Float64 = 1e3
    shed::Float64 = 0.3
    ramp0::Float64 = 0.05
    growth::Float64 = 1.5
    grow_outer::Int = 3
    forcing::Float64 = 0.3
    turb_formed::Float64 = 1e5
    visc_newton::Float64 = 1.0
    accept::Float64 = 30.0
    dt_continuity::Float64 = 2.5e-4
    dt_turb::Float64 = 2.5
    theta_tol::Float64 = 1e-6
    theta_ref::Float64 = 1e-3
    n_outer_max::Int = 5
    cpl_eta::Float64 = 1e-5
    cpl_abs::Float64 = 0.3
    cpl_maxit::Int = 400
    turb_relax::Float64 = 1.0
    vortex_every::Int = 1
    vortex_relax::Float64 = 0.5
    anderson::Int = 30
    anderson_reset::Float64 = 10.0
    anderson_start::Float64 = 0.05
    anderson_stall::Int = 25
    turb_relax0::Float64 = 1.0
    turb_relax_low::Float64 = 0.5
    turb_stall::Int = 15
    tr_every::Int = 10
    tr_hold::Int = 200
    tr_trial::Int = 800
    tr_rest::Int = 50
    tr_wait::Int = 400
    sep_hold::Int = 100
    closing::Int = 2
    load_tol::Float64 = 0.0
    load_window::Int = 50
    max_rejections::Int = 12
    blowup::Float64 = 100.0
    blowup_ref::Float64 = 1.0
    max_restarts::Int = 3
end

const SEP_HOLD_STILL = 1e-4                                                             # the loads stand still (sep_hold): their spread, relative
"The height of the blunt edge the flow separates from: the base's, or the flap's if larger (0: a closed trailing edge)."
function bluff_height(m::PBMesh)
    s = _host(m.bSmag); max(sum(s[_host(m.base)]; init=0.0), 0.5*sum(s[_host(m.baffle)]; init=0.0))
end
"""
    lifting_circulation(mesh, bc, cfg, fs; work, nk=4) -> G

The circulation of the potential start: `kutta_circulation`'s with a closed trailing edge; behind a base or a flap the one that makes the
velocity equal on the two sides of the wake over `nk` columns from one base (or flap) height downstream. A start only: the march finds the
circulation of the solution.
"""
function lifting_circulation(m::PBMesh, bc::BCSet, cfg, fs::FreeStream; work, nk::Integer=4)
    h = bluff_height(m); h > 0 || return kutta_circulation(m, bc, cfg, fs; work, nk)[1]
    b = _host(m.base); xc = _host(m.xc); yc = _host(m.yc); xb = sum(_host(m.bxf)[b])/length(b); yb = sum(_host(m.byf)[b])/length(b)
    up(n) = (m.NIW + m.NIF + n - 1)*m.NJ + 1; lo(n) = (m.NIW - n)*m.NJ + 1
    n0 = something(findfirst(n -> hypot(xc[up(n)] - xb, yc[up(n)] - yb) >= h, 1:m.NIW-nk+1), 1)
    _smooth_wake_circulation(m, bc, cfg, fs, [(up(n), lo(n)) for n in n0:min(n0+nk-1, m.NIW)]; work)[1]
end

"A copy of a PBConfig with some fields replaced."
with_config(cfg::PBConfig; kw...) = PBConfig(; (f => getfield(cfg, f) for f in fieldnames(PBConfig))..., kw...)

# ---- a start with a cell at the floor of k ---------------------------------------------------------------------------
const K_START_LOW = 1e-9                                                                # over the k of the inflow: below it the line solve can call a cut cell solved (2.5e-10 at the defaults)
"""
    free_floor_cells!(st, mesh, bc, w, cfg) -> cells

A flow marched without turb_k_bound can have cells whose k has stayed at the floor. The bound gives such a cell a positive k, but the line solve calls it solved: with so
small a k the split share makes its diagonal huge and its residual tiny. So where the bound acts, k is below K_START_LOW of the inflow's and the cell's own balance (what
feeds it less the bounded correction, over its diagonal) is above that, k starts from this balance. A cell of the laminar part whose balance is as small stays as it is.
"""
function free_floor_cells!(st::PBState, m::PBMesh, bc, w, cfg)
    k_bound_on(cfg) || return 0
    turbulence_steady_residual(st, m, bc, w, cfg); T = w.turb; low = K_START_LOW*T.kin
    cut, q, s, d, k = (_host(x) for x in (T.kcut, T.kbq, T.kshr, T.ksys.diag, T.k)); b = [min((q[c] - s[c]*k[c])/(d[c] - s[c]), T.kin) for c in eachindex(k)]
    a = findall(c -> cut[c] > 0 && k[c] < low < b[c], eachindex(k))
    isempty(a) || for L in 1:NTIME; y = Array(lev(st.rk, L)); y[a] .= cfg.rho_l .* b[a]; copyto!(lev(st.rk, L), y); end
    restore_level!(st); length(a)
end

# ---- snapshots on the device ------------------------------------------------------------------------
const STEADY_SNAP_FIELDS = (:rho, :ux, :uy, :p, :F, :Fb, :rk, :rw, :mut)
"Copy the committed level into the snapshot `s` (a tuple of device vectors) or into a new one; returns (fields, G)."
function _steady_snapshot(st::PBState, G::Float64, old=nothing)
    if old === nothing
        return (map(f -> copy(lev(getfield(st, f), 2)), STEADY_SNAP_FIELDS), G)
    end
    foreach((d, f) -> copyto!(d, lev(getfield(st, f), 2)), old[1], STEADY_SNAP_FIELDS)
    (old[1], G)
end
"Every time level set to the snapshot's fields."
function _steady_restore!(st::PBState, x)
    for (k, f) in enumerate(STEADY_SNAP_FIELDS), L in 1:NTIME; copyto!(lev(getfield(st, f), L), x[k]); end
    st
end
@kernel function _k_lincomb!(y, a::Float64, x, b::Float64)
    i = @index(Global)
    @inbounds y[i] = b*y[i] + a*x[i]
end

# ---- Anderson acceleration of the whole pseudo-step ------------------------------------------------------------------------
# One pseudo-step is a fixed-point map x -> g(x) of the state (flow, k, omega, circulation). Its slow part is a handful of modes: k's
# growth in the few wall-layer cells where the boundary layer turns turbulent, lagged against the flow (measured 23 Dec 2026: 34 of
# 4,608 cells). Anderson's method (type II) starts the next step from sum_j a_j g(x_j), the a_j (sum 1) minimising |sum_j a_j f_j|,
# f = g(x) - x: GMRES on the fixed point, which removes a few outlying modes in as many steps, with no Jacobian of the coupling.
# THE MEASURE of f: u and v over U, p over rho U^2, k and omega by their change in ln, one weight per cell, so that a cell of the wall
# layer counts as much as one of the far field; the combination of k and omega is formed in ln (positive), of the face flux linearly
# (as divergence-free as its members). The converged state is not touched: f = 0 there.
@kernel function _k_logratio!(y, a, b, off::Int32)
    i = @index(Global)
    @inbounds y[off + i] = (a[i] > 0 && b[i] > 0) ? log(a[i]/b[i]) : 0.0
end
@kernel function _k_scaled_diff!(y, a, b, s::Float64, off::Int32)
    i = @index(Global)
    @inbounds y[off + i] = s*(a[i] - b[i])
end
@kernel function _k_logcomb!(y, a::Float64, x)
    i = @index(Global)
    @inbounds y[i] += a*log(max(x[i], 1e-300))
end
@kernel function _k_exp!(y)
    i = @index(Global)
    @inbounds y[i] = exp(y[i])
end
mutable struct AndersonWork
    m::Int
    g::Vector{Any}                # the steps' results (snapshots), oldest first
    f::Vector{Any}                # their scaled changes
    G::Vector{Float64}            # their circulations
    D::Matrix{Float64}            # the changes' dot products
    pool::Vector{Any}
    x0::Any                       # the state the current step starts from
    y::Any                        # the combination, before it is accepted
    resets::Int; used::Int
end
AndersonWork(m::Integer) = AndersonWork(Int(m), Any[], Any[], Float64[], zeros(0, 0), Any[], nothing, nothing, 0, 0)
function _anderson_clear!(A::AndersonWork, keep::Integer=0)
    while length(A.f) > keep
        push!(A.pool, (popfirst!(A.g), popfirst!(A.f))); popfirst!(A.G); A.D = A.D[2:end, 2:end]
    end
    A
end
"Remember the state a step starts from (level 2)."
_anderson_start!(A::AndersonWork, st) = (A.x0 = _steady_snapshot(st, 0.0, A.x0); nothing)
"The step's result (level 2) and its scaled change join the window; the change's norm."
function _anderson_push!(A::AndersonWork, st::PBState, m::PBMesh, cfg, G::Float64)
    be = cfg.backend; nc = m.nc; o = A.x0[1]
    s, f = isempty(A.pool) ? (nothing, KernelAbstractions.zeros(be, Float64, 5nc)) : pop!(A.pool)
    s = _steady_snapshot(st, 0.0, s); n = s[1]
    _launch!(_k_scaled_diff!, be, nc, f, n[2], o[2], 1/cfg.U_ref, Int32(0)); _launch!(_k_scaled_diff!, be, nc, f, n[3], o[3], 1/cfg.U_ref, Int32(nc))
    _launch!(_k_scaled_diff!, be, nc, f, n[4], o[4], 1/(cfg.rho_l*cfg.U_ref^2), Int32(2nc))
    if turb_on(cfg)
        _launch!(_k_logratio!, be, nc, f, n[7], o[7], Int32(3nc)); _launch!(_k_logratio!, be, nc, f, n[8], o[8], Int32(4nc))
    end
    pb_sync(be)
    length(A.f) >= A.m && _anderson_clear!(A, A.m - 1)
    push!(A.g, s); push!(A.f, f); push!(A.G, G); q = length(A.f); D = zeros(q, q); D[1:q-1, 1:q-1] = A.D
    for j in 1:q; D[j, q] = D[q, j] = pb_dot(A.f[j], f; backend=be); end
    A.D = D
    sqrt(D[q, q])
end
"The coefficients a (sum 1) that minimise |sum_j a_j f_j|: least squares on the differences to the last change, small directions dropped."
function _anderson_coefficients(D::Matrix{Float64})
    q = size(D, 1); q == 1 && return [1.0]
    M = [D[i, j] - D[i, q] - D[q, j] + D[q, q] for i in 1:q-1, j in 1:q-1]; b = [D[q, q] - D[i, q] for i in 1:q-1]
    s = [M[i, i] > 0 ? 1/sqrt(M[i, i]) : 0.0 for i in 1:q-1]
    E = eigen(Symmetric(s .* M .* s')); lam = E.values; c = E.vectors'*(s .* b); lmax = maximum(lam)
    lmax > 0 || return vcat(zeros(q - 1), 1.0)
    y = s .* (E.vectors*[lam[i] > 1e-10*lmax ? c[i]/lam[i] : 0.0 for i in 1:q-1])
    a = vcat(y, 1 - sum(y))
    all(isfinite, a) && sum(abs, a) < 1e4 ? a : vcat(zeros(q - 1), 1.0)
end
"""Set every time level to the combination of the window's results; false, state untouched, if it is not finite or its density is not the
uniform one that the SST model requires (`scr`: a cell array to work in)."""
function _anderson_apply!(A::AndersonWork, a, st::PBState, cfg, scr)
    be = cfg.backend; A.y === nothing && (A.y = map(similar, A.g[1][1])); y = A.y
    for (k, f) in enumerate(STEADY_SNAP_FIELDS)
        fill!(y[k], 0.0); lg = f in (:rk, :rw) && turb_on(cfg); n = length(y[k])
        for j in eachindex(a)
            a[j] == 0 && continue
            lg ? _launch!(_k_logcomb!, be, n, y[k], a[j], A.g[j][1][k]) : _launch!(_k_lincomb!, be, n, y[k], a[j], A.g[j][1][k], 1.0)
        end
        lg && _launch!(_k_exp!, be, n, y[k])
    end
    pb_sync(be)
    all(k -> isfinite(pb_maxabs(y[k]; backend=be)), eachindex(y)) || return false
    if turb_on(cfg)
        _launch!(_k_rho_dev!, be, length(y[1]), scr, y[1], cfg.rho_l); pb_sync(be)
        pb_maxabs(scr; backend=be) <= SST_THETA_MAX || return false
    end
    for (k, f) in enumerate(STEADY_SNAP_FIELDS), L in 1:NTIME; copyto!(lev(getfield(st, f), L), y[k]); end
    true
end

"""The circulation in force after step n is that step's entry in the vortex record: a checkpoint is accepted only if its last entry is the
state's circulation."""
_vortex_record!(v, n::Integer) = (!isempty(v.hist) && v.hist[end][1] == n ? (v.hist[end] = (Int(n), v.G)) : push!(v.hist, (Int(n), v.G)); nothing)
"The pressure hierarchy's refusal of a pivot (pbcav_run!'s rule) or of its coarsest operator, which ends a march as :NOT_REACHED; any other error is passed on."
_mg_refusal(e) = e isa ArgumentError && occursin("refused", e.msg) && (occursin("pivot", e.msg) || occursin("build_general_mg", e.msg) || occursin("mg_refresh!: the coarsest", e.msg))

# ---- the march ---------------------------------------------------------------------------------------------------------
"""
    freeair_steady!(st, mesh, bc, cfg, fs; opt=SteadyOptions(), wall_cap, vortex, max_steps, steady_tol, turb_steady_tol, ...)

The free-air run in the steady mode, from the state `st` (level 2) to the time march's own steady rule. Keywords and the
returned tuple are `freeair_run!`'s, with `steady` (accepted pseudo-steps, closing steps, Krylov iterations, accelerated steps, window resets,
returns to the start by the guard, the ec it ended with, the steps taken with d mu_t/dS in the matrix, the least momentum step, and `trial`: how a friction trial ended that came to no
better end (tr_trial), "" without one; only a march with load_tol > 0 tries, so a coarse start, which says it in the log).
`t` counts the continuity step and is no physical time. Outcomes: :STEADY (the rule holds after the closing steps), :SETTLED
(opt.load_tol only: the loads settled, the rule NOT met), :INCOMPLETE (wall cap), :REACHED (max_steps; both also when the steps to close at an earlier converged flow, tr_rest, did not suffice), :STOPPED (request),
:NOT_REACHED (refused steps, or a march that kept diverging: then the state is the start's). The state returned is always the result of an
accepted step or the start, never a combination that no step has followed.
"""
freeair_steady!(st::PBState, m::PBMesh, bc::BCSet, cfg, fs::FreeStream; kw...) =
    with_speed_modes(() -> _freeair_steady!(st, m, bc, cfg, fs; kw...), cfg)
function _freeair_steady!(st::PBState, m::PBMesh, bc::BCSet, cfg, fs::FreeStream; opt::SteadyOptions=SteadyOptions(),
                          wall_cap::Real, vortex=nothing, max_steps::Integer=typemax(Int), steady_tol::Real=1e-6,
                          vortex_tol::Real=1e-6, turb_steady_tol=nothing, history=nothing, work=nothing,
                          ledger::PBLedger=PBLedger(), on_step=nothing, control=nothing, stop_requested=nothing)
    fs.rho == cfg.rho_l || throw(ArgumentError("freeair_steady!: FreeStream.rho differs from PBConfig.rho_l"))
    cfg.coupling === :coupled || throw(ArgumentError("freeair_steady!: coupling = :coupled only"))
    (wall_cap > 0 && isfinite(wall_cap)) || throw(ArgumentError("freeair_steady!: a wall cap (> 0 s) is required"))
    steady_tol > 0 || throw(ArgumentError("freeair_steady!: steady_tol must be > 0"))
    sst = turb_on(cfg)
    sst && check_turb_steady_tol(cfg, turb_steady_tol)
    be = cfg.backend; w = work === nothing ? pbwork(m, bc, cfg) : work; lw = LoadsWork(m; backend=be)
    ledger.nsteps == 0 && ledger_init!(ledger, m, st, w, cfg)
    history === nothing || println(history, LOADS_HISTORY_HEADER)
    base = with_config(cfg; pseudo_dtmax=opt.dtmax, mom_accept=opt.accept, dt_turb=opt.dt_turb, extrapolate=false, predict_reject=false,
                       n_outer_max=opt.n_outer_max, cpl_eta=opt.cpl_eta, cpl_abs=opt.cpl_abs, cpl_maxit=opt.cpl_maxit,
                       turb_mut=:frozen, turb_mut_base=:committed, turb_step_relax=opt.turb_relax, turb_accel=true)
    goal_floor = 0.1*steady_tol; dtfloor = opt.shed*bluff_height(m)/fs.U
    recs = NamedTuple[]; tally = Dict{Symbol,Int}(); t0 = time(); n0 = st.nstep
    fac = opt.ramp0; nrej = 0; closing = false; nclose = 0; nlin = 0
    outcome = :REACHED; refusal = ""; reason = :none; stalled = :none
    AA = AndersonWork(opt.anderson); accel = false; ecn = min(opt.ec0, opt.ec); nback = 0; sref = NaN
    start = _steady_snapshot(st, vortex === nothing ? 0.0 : vortex.G)                # the guard's way back
    mixed = false                                                                    # the committed state is a combination, not a step's result
    function back!(x, G)                                                             # to a stored state and its circulation
        _steady_restore!(st, x)
        vortex === nothing || (vortex.G = G; set_farfield!(bc, m, fs, G; backend=be); _vortex_record!(vortex, st.nstep))
        nothing
    end
    relax0 = opt.turb_relax0; tbest = Inf; tstall = 0; vnewton = false; nvn = 0; nmix = 0; abest = Inf; astall = 0
    sep = sst && w.turb.a1 !== nothing && opt.sep_hold > 0; hbest = Inf; hstall = 0; nheld = 0; sst && (w.turb.hold = false; w.turb.cut = 1.0)
    release!() = (hbest = Inf; hstall = 0; nheld = 0; sst && (w.turb.hold = false); nothing)
    togo(e, d, k, w) = max(e/steady_tol, d/vortex_tol, sst ? max(k, w)/turb_steady_tol : 0.0)        # how far from the stop: the largest ratio to its tolerance
    sbest = Inf; still = 0                                                           # steps since it last halved (tr_hold)
    ncut = 0; lcut = 0; cmin = 1.0                                                   # steps with a cut k-omega step, the last of them, the smallest part taken
    function loads_still()                                                           # over the load window, whatever the residuals do (sep_hold)
        length(recs) - lcut >= opt.load_window || return false                       # with a cut k-omega step the loads stand still for another reason
        h = @view recs[end-opt.load_window+1:end]; spread(f) = maximum(f, h) - minimum(f, h)
        spread(x -> x.CL) <= SEP_HOLD_STILL*max(abs(h[end].CL), 0.1) && spread(x -> x.CD) <= SEP_HOLD_STILL*abs(h[end].CD)
    end
    tr = sst ? w.turb.tr : nothing; tr !== nothing && tr.ncrit == 0 && (tr = nothing); ntr = 0
    readtr!() = (i = _host(lw.pbf)[tr.faces]; read_transition!(tr, (i .- fs.p_inf) ./ qinf(fs), fs.U*fs.chord*cfg.rho_l/cfg.mu, tr.friction ? wall_friction(tr, _host(lw.fvx), _host(lw.fvy)) : nothing))
    taken_up(why) = @printf("PB TRANSITION: %s with the surface pressure alone: from step %d on this mesh of %d cells on the wall friction is read as well (stations %.4f %.4f)\n", why, length(recs), m.nc, transition_stations(tr)...)
    tr0 = tr === nothing ? nothing : (tr.up.s, tr.lo.s)
    kept = nothing                                                                   # an end with a station left far from its reading, while the friction is tried (tr_trial)
    function try_friction!(o)
        opt.load_tol > 0 && opt.tr_trial > 0 && tr !== nothing || return false
        was = (deepcopy(tr.up), deepcopy(tr.lo), tr.moves, tr.exact); take_up!(tr) || return false
        kept = (outcome=o, state=_steady_snapshot(st, vortex === nothing ? 0.0 : vortex.G), was=was, n=length(recs)); true
    end
    rest = nothing; inplace = false; cap = float(wall_cap); limit = max_steps        # the converged flow nearest to its readings (tr_rest)
    from_reading(stations) = maximum(q -> abs(q.r - q.s), stations)
    function keep_rest!(was, moves)                                                  # `was`: the stations before their move, `moves`: those made until then
        gap = from_reading(was); gap <= TRANSITION_FAR && (rest === nothing || gap < rest.gap) || return
        rest = (state=_steady_snapshot(st, vortex === nothing ? 0.0 : vortex.G, rest === nothing ? nothing : rest.state), was=was, moves=moves, gap=gap, n=length(recs), friction=tr.friction, held=nheld, a1=nheld > 0 ? copy(w.turb.a1) : nothing); nothing
    end
    waited() = opt.tr_wait > 0 && rest !== nothing && kept === nothing && !closing && still >= opt.tr_wait && (nheld == 0 || st.nstep - nheld >= opt.tr_wait)      # no nearer to the next rest for so long, nor since cells were held
    function to_rest!(; wait=false)                                                  # the steps or the time are used up, or it has waited: once, and not while a trial has its own end to go back to
        (rest === nothing || kept !== nothing) && return false
        steps = length(recs) >= limit; closing && !inplace && readtr!(); inplace || wait || (outcome = steps ? :REACHED : :INCOMPLETE)
        if closing && !inplace && (gap = from_reading((tr.up, tr.lo))) <= rest.gap    # at rest already, and nearer: the steps to close are all it lacks; the kept flow stays for the case that they do not suffice
            inplace = true; gap > TRANSITION_NEAR && (tr.back = length(recs))
            @printf("PB TRANSITION: %s used up while the flow closes with its stations within %.4f chord of their readings: up to %d steps more\n", steps ? "the steps are" : "the time is", gap, opt.tr_rest)
        else
            back!(rest.state...); tr.up, tr.lo = rest.was; tr.moves = rest.moves; tr.friction = rest.friction; tr.back = rest.n; set_laminar!(w.turb, m, be)
            release!(); _anderson_clear!(AA); mixed = false; vnewton = false; closing = true; nclose = 0
            rest.held > 0 && (copyto!(w.turb.a1, rest.a1); w.turb.hold = true; nheld = rest.held)            # the cells held as they were there
            steady = steady_residual(st, m, bc, w, cfg); restore_level!(st)
            @printf("PB TRANSITION: %s with the flow on its way to the next rest: back to that of step %d, its stations within %.4f chord of their readings\n", wait ? "no progress in $still steps" : steps ? "the steps are used up" : "the time is used up", rest.n, rest.gap); rest = nothing
        end
        nrej = 0; limit = max(wait ? limit : 0, length(recs) + opt.tr_rest); cap = max(cap, time() - t0 + wall_cap/4); true
    end
    function starttr!()                                                              # the stations handed on, or those that the start's pressure asks for
        tr === nothing && return
        restart_transition!(tr, tr0...); set_laminar!(w.turb, m, be); tr.handed && return
        steady_residual(st, m, bc, w, cfg); airfoil_loads!(lw, st, m, bc, w, cfg, fs); readtr!(); follow_transition!(tr, false); set_laminar!(w.turb, m, be)
    end
    st.dt = opt.dt_continuity; restore_level!(st); starttr!()
    nfree = free_floor_cells!(st, m, bc, w, cfg); nfree > 0 && (_steady_snapshot(st, start[2], start); println("steady march: k raised from the floor in ", nfree, " cells of the start"))
    steady = steady_residual(st, m, bc, w, cfg); sk = NaN; sw = NaN
    isfinite(steady) || throw(ArgumentError("freeair_steady!: the start state has no finite steady residual")); steady0 = steady
    while length(recs) < limit || to_rest!()
        st.dt = closing ? cfg.dt : opt.dt_continuity
        limiter = vnewton ? (cpl_visc_newton=opt.visc_newton, turb_mut=:iterate, turb_mut_base=:extrapolated) : (;)
        cs = with_config(base; limiter..., turb_step_relax=accel ? opt.turb_relax : relax0, pseudo_ec=fac*ecn, pseudo_ev=fac*opt.ev, pseudo_dtmin=fac*dtfloor, mom_tol=max(opt.forcing*steady, goal_floor),
                         theta_tol=closing ? cfg.theta_tol : opt.theta_tol*min(1.0, steady/opt.theta_ref))
        accel && _anderson_start!(AA, st)
        acc, why, info = try
            pimple_step!(st, m, bc, w, cs)
        catch e
            _mg_refusal(e) || rethrow()
            refusal = e.msg; (false, :mg_refused, nothing)
        end
        if info === nothing
            if mixed                                                  # the combination may be at fault, as below
                tally[why] = get(tally, why, 0) + 1; ledger.rejections[why] = get(ledger.rejections, why, 0) + 1
                back!(AA.g[end][1], AA.G[end]); _anderson_clear!(AA); AA.resets += 1; mixed = false; refusal = ""
                steady = steady_residual(st, m, bc, w, cfg); restore_level!(st); continue
            end
            outcome = :NOT_REACHED; reason = :mg_refused; stalled = :linear; break
        end
        nlin += sum(info.fcg; init=0)
        sst && w.turb.cut < 1 && (ncut += 1; lcut = length(recs) + 1; cmin = min(cmin, w.turb.cut))
        if !acc
            ledger.rejections[why] = get(ledger.rejections, why, 0) + 1; tally[why] = get(tally, why, 0) + 1
            ledger.last_rejection = rejection_record(why, info, st, m, bc, w, cs)
            nrej += 1
            if nrej > opt.max_rejections
                outcome = :NOT_REACHED; reason = why; stalled = ledger.last_rejection.stalled
                refusal = "freeair_steady!: $nrej consecutive rejections, last $why; " * rejection_text(ledger.last_rejection, cs); break
            end
            if mixed                                                  # the combination may be at fault: the last step's result, a new window
                back!(AA.g[end][1], AA.G[end]); _anderson_clear!(AA); AA.resets += 1; mixed = false
                steady = steady_residual(st, m, bc, w, cfg); restore_level!(st)
                nmix += 1; nmix % 3 == 0 && (fac /= 2)                # one combination after another refused: the step is too large as well
            else
                fac /= 2
            end
        else
            mixed && (nmix = 0); vnewton && (nvn += 1)
            nrej = 0; mixed = false; commit_level!(st); ledger_update!(ledger, m, st, w, cs); closing && (nclose += 1)
            steady = steady_residual(st, m, bc, w, cfg); trnew = false
            sst && ((sk, sw) = turbulence_steady_residual(st, m, bc, w, cfg))
            if sst && !accel && fac >= 1
                max(sk, sw) < 0.9*tbest ? (tbest = max(sk, sw); tstall = 0) : (tstall += 1)
                tstall >= opt.turb_stall && (relax0 = min(relax0, opt.turb_relax_low))
            end
            L = airfoil_loads!(lw, st, m, bc, w, cfg, fs); fl = boundary_fluxes(lw, st, m; backend=be)
            G0 = vortex === nothing ? 0.0 : vortex.G
            defect = vortex === nothing ? 0.0 : abs(0.5*L.CL*fs.U*fs.chord - G0)
            r = (step=st.nstep, t=st.t, dt=st.dt_prev, outer=info.outer, linear_its=sum(info.fcg; init=0), steady=steady, L...,
                 Gamma=G0, flux_far=fl.far, flux_outlet=fl.outlet, flux_net=fl.net, mass_step_err_max=ledger.step_err_max,
                 Gamma_defect=defect, steady_k=sk, steady_w=sw, ec=fac*ecn, closing=closing, wall=time() - t0)
            push!(recs, r)
            history === nothing || (println(history, join((r.step, r.t, r.dt, r.outer, r.linear_its, r.steady, r.CL, r.CD, r.CDp,
                r.CDf, r.CM, r.Gamma, r.flux_far, r.flux_outlet, r.flux_net, r.mass_step_err_max, r.Gamma_defect, r.steady_k,
                r.steady_w), ",")); flush(history))
            on_step === nothing || on_step(st, r, ledger)
            isnan(sref) && (sref = max(steady0, steady, opt.blowup_ref))
            if !(isfinite(steady) && isfinite(L.CL) && steady <= opt.blowup*sref)       # diverged: from the start again, half the step
                kept === nothing || (outcome = :NOT_REACHED; reason = :diverged; break)  # in a trial: back to the kept end
                if nback == opt.max_restarts
                    back!(start[1], start[2])
                    tr === nothing || (tr.back = 0); outcome = :NOT_REACHED; reason = :diverged; refusal = "freeair_steady!: the march diverged $(nback + 1) times, last at ec $ecn"; break
                end
                nback += 1; ecn = min(opt.ec0, opt.ec)/2^nback; fac = opt.ramp0; closing = false; accel = false; relax0 = opt.turb_relax0; tbest = Inf; tstall = 0; vnewton = false; abest = Inf; astall = 0; release!()
                _anderson_clear!(AA); back!(start[1], start[2]); st.dt = opt.dt_continuity; restore_level!(st); starttr!(); sbest = Inf; still = 0; steady = steady_residual(st, m, bc, w, cfg); restore_level!(st)
                @printf("PB STEADY GUARD: diverged at step %d (steady residual %.2e, limit %.2e); back to the start with Ec %.3g\n", r.step, r.steady, opt.blowup*sref, ecn)
                continue
            end
            met = steady <= steady_tol && defect <= vortex_tol && (!sst || (sk <= turb_steady_tol && sw <= turb_steady_tol))
            tr === nothing || (q = togo(steady, defect, sk, sw); q < 0.5*sbest ? (sbest = q; still = 0) : (still += 1))
            if tr !== nothing && !closing && ((ntr += 1) % opt.tr_every == 0 || met) && length(recs) < max_steps
                readtr!(); alone = !tr.friction; was = met ? (deepcopy(tr.up), deepcopy(tr.lo)) : nothing; moves = tr.moves; way = follow_transition!(tr, met, opt.tr_hold > 0 && still >= opt.tr_hold)
                if met && way > 0
                    opt.tr_rest > 0 && kept === nothing && keep_rest!(was, moves); at(q) = _interp1(tr.S, tr.x, q)
                    @printf("PB TRANSITION: at rest at step %d with CL %.5f, CD %.6f: stations %.4f %.4f, readings %.4f %.4f; on to %.4f %.4f\n", length(recs), L.CL, L.CD, at(was[1].s), at(was[2].s), at(was[1].r), at(was[2].r), transition_stations(tr)...)
                end
                (way > 0 || alone && tr.friction) && (sbest = Inf; still = 0)
                alone && tr.friction && taken_up("no rest")
                if way > 0                                   # another problem from here: its residual, a new window
                    set_laminar!(w.turb, m, be); _anderson_clear!(AA); abest = Inf; astall = 0; met = false; release!(); steady = steady_residual(st, m, bc, w, cfg); restore_level!(st); trnew = true
                end
            end
            over = met && closing && nclose >= opt.closing ? :STEADY : :none
            met && !closing && (closing = true; nclose = 0)      # and stays: the caller's step from here
            if over === :none && opt.load_tol > 0 && !closing && !trnew && length(recs) - lcut >= opt.load_window && fac >= 1
                h = @view recs[end-opt.load_window+1:end]
                spread(f) = maximum(f, h) - minimum(f, h)
                if spread(x -> x.CL) <= opt.load_tol*max(abs(L.CL), 0.1) && spread(x -> x.CD) <= opt.load_tol*abs(L.CD) &&
                        defect <= opt.load_tol*max(abs(L.CL), 0.1)
                    over = :SETTLED
                end
            end
            if over !== :none && kept === nothing && try_friction!(over)
                taken_up("an end but stations far from their readings"); closing = false; nclose = 0; sbest = Inf; still = 0; lcut = length(recs)
            elseif over === :STEADY || over === :SETTLED && (kept === nothing || settled(tr))
                outcome = over; break
            end
            kept !== nothing && length(recs) - kept.n >= opt.tr_trial && break
            if vortex !== nothing && !met && st.nstep % opt.vortex_every == 0
                vortex.G += opt.vortex_relax*(0.5*L.CL*fs.U*fs.chord - vortex.G)
                set_farfield!(bc, m, fs, vortex.G; backend=be); _vortex_record!(vortex, st.nstep)
            end
            if !accel && opt.anderson > 0 && fac >= 1 && (!sst || max(sk, sw) <= opt.anderson_start)
                accel = true
            elseif accel && !(met && closing) && !trnew
                far = togo(steady, defect, sk, sw)
                far < 0.5*abest ? (abest = far; astall = 0) : (astall += 1)
                if sep && nheld == 0
                    far < 0.5*hbest ? (hbest = far; hstall = 0) : (hstall += 1)
                    if hstall >= opt.sep_hold && loads_still(); separation_hold!(w, m, cfg); nheld = st.nstep; _anderson_clear!(AA); abest = far; astall = 0; end      # another map from here: a new window
                end
                opt.anderson_stall > 0 && astall >= opt.anderson_stall && (_anderson_clear!(AA, 1); AA.resets += 1; abest = far; astall = 0)
                _anderson_push!(AA, st, m, cfg, vortex === nothing ? 0.0 : vortex.G); D = AA.D; nq = size(D, 1)
                if nq > 1 && D[nq, nq] > opt.anderson_reset^2*minimum(D[j, j] for j in 1:nq)
                    _anderson_clear!(AA, 1); AA.resets += 1                       # the window no longer describes the map here
                elseif nq > 1 && (a = _anderson_coefficients(D); _anderson_apply!(AA, a, st, cfg, w.scr))
                    AA.used += 1; mixed = true
                    if vortex !== nothing; vortex.G = sum(a .* AA.G); set_farfield!(bc, m, fs, vortex.G; backend=be); _vortex_record!(vortex, st.nstep); end
                    steady = steady_residual(st, m, bc, w, cfg)            # at the combination, whose mu_t it forms from k, omega and u
                    sst && foreach(L -> copyto!(lev(st.mut, L), lev(st.mut, 1)), 2:NTIME); restore_level!(st)
                    if !isfinite(steady)                                   # no use: the step's own result again
                        back!(AA.g[end][1], AA.G[end]); _anderson_clear!(AA); AA.resets += 1; mixed = false
                        steady = steady_residual(st, m, bc, w, cfg); restore_level!(st)
                    end
                end
            end
            fac < 1 && info.outer <= opt.grow_outer && (fac = min(1.0, fac*opt.growth))
            if cfg.turbulence === :sst && accel && !vnewton && opt.visc_newton > 0 && max(sk, sw) <= opt.turb_formed*turb_steady_tol
                vnewton = true; _anderson_clear!(AA, 1)
            end
            accel && fac >= 1 && (ecn = min(opt.ec/2^nback, ecn*opt.ec_growth))
        end
        if stop_requested !== nothing && stop_requested(st); outcome = :STOPPED; break; end
        waited() && to_rest!(; wait=true)
        if time() - t0 >= cap && !to_rest!(); outcome = :INCOMPLETE; break; end
    end
    ended = ""                                                                       # how a trial ended that came to no better end
    if kept !== nothing && outcome !== :STOPPED && !(outcome in (:STEADY, :SETTLED) && settled(tr))        # the trial came to no better end
        ended = string(outcome in (:STEADY, :SETTLED) ? "at rest with a station still far from its reading" : reason === :diverged ? @sprintf("diverged, steady residual %.2e", recs[end].steady) :
                       reason === :mg_refused ? "the pressure solver refused its matrix" : reason !== :none ? "a step refused again and again, $reason" : outcome === :INCOMPLETE ? "out of time" : "out of steps", @sprintf(", stations %.4f %.4f", transition_stations(tr)...))
        back!(kept.state...); mixed = false; tr.up, tr.lo, tr.moves, tr.exact = kept.was; tr.friction = false; set_laminar!(w.turb, m, be); release!()
        steady = steady_residual(st, m, bc, w, cfg); outcome = kept.outcome; refusal = ""; reason = :none; stalled = :none
        println("PB TRANSITION: no such end in ", length(recs) - kept.n, " steps with the friction read (", ended, "): back to step ", kept.n, ", on the surface pressure alone")
    end
    mixed && back!(AA.g[end][1], AA.G[end]); restore_level!(st)
    misfits = nheld > 0 ? separation_misfits(w, m, st, bc, cfg) : (0, 0); sst && (w.turb.hold = false)
    ncut > 0 && @printf("steady march: a shorter k-omega step in %d of %d steps, the least %.2g of the full one\n", ncut, length(recs), cmin)
    control === nothing || merge!(control, Dict{String,Any}("streak" => 0, "nrej" => 0, "nstall" => 0, "tally" => Dict{String,Int}()))
    L = airfoil_loads!(lw, st, m, bc, w, cfg, fs); fl = boundary_fluxes(lw, st, m; backend=be); tr === nothing || readtr!()
    (outcome=outcome, t=st.t, nstep=st.nstep - n0, dt=st.dt, wall=time() - t0, refusal=refusal, tally=copy(ledger.rejections),
     history=recs, ledger=ledger, marches=1, reason=reason, stalled=stalled, last_rejection=ledger.last_rejection, loads=L, fluxes=fl,
     hist=recs, vortex=vortex, lw=lw,
     steady=(steps=length(recs), closing=nclose, krylov=nlin, accelerated=AA.used, resets=AA.resets, restarts=nback, ec=ecn, limiter_steps=nvn, dtfloor, held=nheld, misfits, cut_steps=ncut, least_cut=cmin, trial=ended))
end

# ---- the start from the coarsened mesh -----------------------------------------------------------------------------------------------------
"""
    coarsen_blocks(b::CBlocks) -> (c, ri, rj, rs)

Every second node in each direction whose cell counts are even (ri along both blocks, rj across the C block, rs across the strip = 2,
else 1). The coarse nodes are nodes of `b`, so the wall, the trailing edge or base and the far field stay where they are.
"""
function coarsen_blocks(b::CBlocks)
    ri = iseven(b.NIW) && iseven(b.NIF) ? 2 : 1; rj = iseven(b.NJ) ? 2 : 1; rs = b.NS > 0 && iseven(b.NS) ? 2 : 1
    X = b.X[1:ri:end, 1:rj:end]; Y = b.Y[1:ri:end, 1:rj:end]
    Xs = b.NS > 0 ? b.Xs[1:ri:end, 1:rs:end] : b.Xs; Ys = b.NS > 0 ? b.Ys[1:ri:end, 1:rs:end] : b.Ys
    length(b.kind) == b.NI || throw(ArgumentError("coarsen_blocks: one outer-face kind per i-cell expected"))
    CBlocks(string(b.label, "+coarse"), b.NI ÷ ri, b.NJ ÷ rj, b.NIW ÷ ri, b.NIF ÷ ri, X, Y, b.kind[1:ri:end], b.NS > 0 ? b.NIs ÷ ri : b.NIs, b.NS ÷ rs, Xs, Ys,
            b.level, (h64(X), h64(Y), b.NS > 0 ? h64(Xs) : "", b.NS > 0 ? h64(Ys) : "")), ri, rj, rs
end
"A flap's cuts on the coarsened mesh: the same column, half the faces (rounded up, so that its height is kept to within one coarse cell)."
coarsen_cuts(cuts, ri, rj) = [BaffleCut(; dir=c.dir, line=(c.line - 1) ÷ ri + 1, lo=(c.lo - 1) ÷ rj + 1, hi=cld(c.hi, rj), plate=c.plate, front=c.front) for c in cuts]
"""
    prolong_state!(st, mesh, bc, cfg, fs, G, stc, meshc, ri, rj; work, rs=rj)

Start `st` on `mesh` from the committed state `stc` of its coarsening `meshc`: u, v, p linear in the index space of each block
(extrapolated in the half cell at its edges), k, omega and mu_t the same on their logarithms; the far field at the circulation G;
then the face fluxes and one projection, so that the start is divergence-free.
"""
function prolong_state!(st::PBState, m::PBMesh, bc::BCSet, cfg, fs::FreeStream, G::Real, stc::PBState, mc::PBMesh, ri::Integer,
                        rj::Integer; work, rs::Integer=rj)
    be = cfg.backend; blk = _host(m.cblk); ci = _host(m.ci); cj = _host(m.cj)
    at(c, r) = r == 1 ? Float64(c) : (c + 0.5)/2
    function interp(A, logv)
        B = logv ? log.(max.(A, 1e-300)) : A; out = Vector{Float64}(undef, m.nc)
        for c in 1:m.nc
            b = Int(blk[c]); ni = mc.blk_ni[b+1]; nj = mc.blk_nj[b+1]; x = at(ci[c], ri); y = at(cj[c], b == 0 ? rj : rs)
            i0 = clamp(floor(Int, x), 1, max(ni - 1, 1)); j0 = clamp(floor(Int, y), 1, max(nj - 1, 1))
            i1 = min(i0 + 1, ni); j1 = min(j0 + 1, nj); tx = ni > 1 ? x - i0 : 0.0; ty = nj > 1 ? y - j0 : 0.0
            v = (1-tx)*(1-ty)*B[cell_index(mc, b, i0, j0)] + tx*(1-ty)*B[cell_index(mc, b, i1, j0)] +
                (1-tx)*ty*B[cell_index(mc, b, i0, j1)] + tx*ty*B[cell_index(mc, b, i1, j1)]
            out[c] = logv ? exp(v) : v
        end
        out
    end
    set_farfield!(bc, m, fs, G; backend=be)
    f = map(x -> interp(_host(lev(getfield(stc, x), 2)), false), (:ux, :uy, :p)); n = Ref(0)
    init_state!(st, m, (x, y) -> (n[] += 1; (f[1][n[]], f[2][n[]], f[3][n[]])); rho_l=cfg.rho_l, backend=be)   # cells in order
    n[] == m.nc || error("prolong_state!: init_state! no longer visits the cells once, in order")
    for x in (:rk, :rw, :mut)
        turb_on(cfg) || break
        d = _dev(be, interp(_host(lev(getfield(stc, x), 2)), true)); for L in 1:NTIME; copyto!(lev(getfield(st, x), L), d); end
    end
    project_start!(st, m, bc, cfg; work, bernoulli=false)
end

"""
    steady_coarse_start!(st, mesh, blocks, bc, cfg, fs, vortex; baffle=nothing, work, wall_cap, max_steps, steady_tol=1e-6, turb_steady_tol=1e-7, opt=SteadyOptions(), min_cells=15_000, nest_cells=100_000, tol=1e-3) -> NamedTuple

Start `st` from the solution on the mesh's coarsening (every second node each way; `baffle`: the flap's BafflePlan): that mesh is marched by the steady mode from
its own lifting start until CL and CD vary by less than `tol` over opt.load_window steps, and its state is prolonged. A coarsened mesh of more than
`nest_cells` cells starts from its own coarsening in the same way (175,104 cells of a flapped section diverged twice from the lifting start and took 4 s a
step; meshes of up to 4 nest_cells cells are not affected). Returns (used, why, cells, steps, krylov, wall, CL, CD, nested, nested_why), nested the cells of that
coarser mesh or 0, nested_why the reason when that start was tried and not used; steps, krylov and wall count both, and so do the two limits. `st`, the far field and `vortex` are left as they were, with used = false, when there is
no coarsening to use: a flap whose plan is not given or whose column has no coarse node, odd cell counts, fewer than `min_cells` cells (4,608 cells at 14 degrees gave a start that cost
more than it saved; 18,432 were enough for 73,728) or a coarse march that did not settle within `wall_cap` seconds and `max_steps` steps
(give it a part of the run's own: a flow that never settles must leave the run its time). steady_tol and turb_steady_tol are the run's.
"""
function steady_coarse_start!(st::PBState, m::PBMesh, b::CBlocks, bc::BCSet, cfg, fs::FreeStream, vortex; baffle=nothing, work, wall_cap::Real,
                              max_steps::Integer=typemax(Int), steady_tol::Real=1e-6, turb_steady_tol=nothing,
                              opt::SteadyOptions=SteadyOptions(), min_cells::Integer=15_000, nest_cells::Integer=100_000, tol::Real=1e-3, on_step=nothing, stop_requested=nothing)
    no(why; cells=0, steps=0, krylov=0, wall=0.0, CL=NaN, CD=NaN, nested=0, nested_why="") = (; used=false, why, cells, steps, krylov, wall, CL, CD, nested, nested_why)
    vortex === nothing && return no("no point vortex")
    isempty(_host(m.baffle)) || baffle !== nothing || return no("a flap without its plan")
    (iseven(b.NIW) && iseven(b.NIF) && iseven(b.NJ)) || return no("odd cell counts")
    m.nc ÷ 4 >= min_cells || return no("the coarse mesh would have $(m.nc ÷ 4) cells, fewer than $(min_cells)")
    be = cfg.backend; bk, ri, rj, rs = coarsen_blocks(b)
    cuts = baffle === nothing ? nothing : collect(BaffleCut, baffle.cuts)
    cuts === nothing || all(c -> c.dir === :i && isodd(c.line), cuts) || return no("the flap's column has no coarse node")
    kc = cuts === nothing ? nothing : coarsen_cuts(cuts, ri, rj); mc = to_backend(be, build_faces(bk; backend=CPU(), baffle=kc)); bcc = freeair_bcset(mc, fs; backend=be)
    wc = pbwork(mc, bcc, cfg); stc = allocate_state(mc; backend=be)
    G = try
        g = lifting_circulation(mc, bcc, cfg, fs; work=wc); vortex_projection_start!(stc, mc, bcc, cfg, fs, g; work=wc); g
    catch e
        _mg_refusal(e) || rethrow()
        return no("the coarse mesh's pressure hierarchy was refused"; cells=mc.nc)
    end
    pv = PointVortex(; relax=vortex.relax, every=vortex.every, G)
    o = SteadyOptions(; (f => getfield(opt, f) for f in fieldnames(SteadyOptions))..., load_tol=Float64(tol))
    q = mc.nc > nest_cells ? steady_coarse_start!(stc, mc, bk, bcc, cfg, fs, pv; baffle=kc === nothing ? nothing : (; cuts=kc), work=wc, wall_cap=wall_cap/2,
                                                  max_steps, steady_tol, turb_steady_tol, opt, min_cells, nest_cells, tol, on_step, stop_requested) : no("")
    e = (cells=mc.nc, nested=q.used ? q.cells : 0, nested_why=q.why, steps=q.steps, krylov=q.krylov, wall=q.wall)
    stop_requested !== nothing && stop_requested(stc) && return no("stopped"; e...)
    (q.wall < wall_cap && q.steps < max_steps) || return no("its own start from a coarser mesh used up the time or the steps"; e...)
    r = freeair_steady!(stc, mc, bcc, cfg, fs; opt=o, wall_cap=wall_cap - q.wall, max_steps=max_steps - q.steps, vortex=pv, steady_tol, turb_steady_tol, work=wc, on_step, stop_requested)
    d = (; e..., steps=q.steps + r.nstep, krylov=q.krylov + r.steady.krylov, wall=q.wall + r.wall, CL=r.loads.CL, CD=r.loads.CD)
    r.outcome in (:SETTLED, :STEADY) || return no("the coarse march ended $(r.outcome)"; d...)
    prolong_state!(st, m, bc, cfg, fs, pv.G, stc, mc, ri, rj; work, rs); vortex.G = pv.G
    if turb_on(cfg) && cfg.sst_ncrit > 0                                  # its stations as well
        hand_on!(work.turb.tr, wc.turb.tr); set_laminar!(work.turb, m, be)
    end
    (; used=true, why="", d...)
end
"""The receipt of the steady mode's settings, with the knobs it does not read (they keep their place in PB KNOBS and PB FREEAIR CONFIG, so a
caller that sets them for the time march is told here)."""
steady_mode_line(opt::SteadyOptions=SteadyOptions()) = "PB STEADY MODE: " * join((string(f, "=", getfield(opt, f)) for f in fieldnames(SteadyOptions)), " ") *
    "; not read in this mode: PB_START_DT PB_N_OUTER_MAX PB_CPL_ETA PB_CPL_MAXIT PB_TURB_STEP_RELAX PB_TURB_MUT PB_TURB_MUT_BASE PB_VORTEX_EVERY PB_VORTEX_RELAX; " *
    "PB_DT and the step tolerances hold in the closing steps; k and omega solves that need more than turb_sweeps_max sweeps go on accelerated"
"The receipt of a coarse start."
coarse_start_line(q) = q.used ?
    @sprintf("PB STEADY START: from %d cells%s, %d steps, %d Krylov iterations, %.1f s, CL %.6f, CD %.7f", q.cells, q.nested > 0 ? " (these from $(q.nested))" : isempty(q.nested_why) ? "" : " (their own start from a coarser mesh was not used: $(q.nested_why))", q.steps, q.krylov, q.wall, q.CL, q.CD) :
    "PB STEADY START: on the full mesh (no coarse start: $(q.why))"
