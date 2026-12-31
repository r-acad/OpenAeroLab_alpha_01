# Adjoint sensitivities with free transition (6 Dec 2026; cross-transfer plan item L3; the transonic optimiser's coupling,
# ../transonic/design/opt_transition.jl, development notes section 119). Included after cav_adjoint.jl.
# The design's flow is the fixed point of run_case.jl's key trans=en: R(q, X, t) = 0 with the trips t = (upper, lower) equal to the
# e^N reading T(q, X) of that flow's wall pressure (cav_trans.jl). Along a displacement e of the section,
#     (J + U V') dq = -(R_X e + U W e),      dF/de = F_X e - psi~ . (R_X e) - (psi~ . U) (W e),      (J + U V')^T psi~ = (dF/dq)^T
# with U = dR/dt (two columns: central differences of the residual with one trip moved by h; the residual is piecewise linear in a
# trip, through the ramp of the production factor), V = dT/dq (the reading's derivative against each wall face's pressure
# coefficient, central differences, carried to the density and vapour unknowns of the first-row cell by dual numbers through the
# equation of state) and W e = dT/de at fixed q (central difference of the reading on the displaced meshes). The coupled adjoint
# comes from the plain factorisation by Sherman-Morrison-Woodbury, two more back-solves:
#     psi~ = psi - Z (I + U'Z)^{-1} U' psi,      Z = J^{-T} V.
# The trips themselves are functionals (gradient V, partial W e): their adjoints give d(trip)/de, the sharpest check of the coupling
# (test_adjoint_en.jl). A trip held at a bound of the loop (0.005 or 1.0) does not follow the reading: its V and W are zero.
# Limits: the far-field vortex's strength (VORTEX) is held, as in cav_adjoint.jl.
include(joinpath(@__DIR__, "cav_trans.jl"))

"U = dR/dt at the state's trips: N x 2 (upper, lower), central differences with step h (chords)."
function en_dRdt(C::Cav, q::Array{Float64,3}; h=1e-3)
    TRIP_ON[] || error("free-transition coupling: the state carries no trips (trip_upper / trip_lower)")
    t = (TRIP_UPPER[], TRIP_LOWER[]); refs = (TRIP_UPPER, TRIP_LOWER); U = zeros(length(q), 2)
    try
        for k in 1:2
            refs[k][] = t[k] + h; Rp = vec(copy(residual(C, q))); refs[k][] = t[k] - h; Rm = vec(copy(residual(C, q))); refs[k][] = t[k]
            U[:, k] = (Rp .- Rm) ./ (2h)
        end
    finally
        TRIP_UPPER[] = t[1]; TRIP_LOWER[] = t[2]
    end
    U
end

"""V = dT/dq of the e^N reading at the state: N x 2 (upper, lower); nonzero on the density and vapour unknowns of the foil's first-row cells
(under a wall key, cav_lin.jl wall_keys: on every unknown of the wall pressure's stencil, from wall_flux_jacobian)."""
function en_dtdq(C::Cav, q::Array{Float64,3}; ncrit=9.0, mach=0.02, hc=1e-5)
    G = C.G; P = C.P; xm, ym, cp = trans_wall(C, q); V = zeros(length(q), 2)
    Dw = wall_keys() ? wall_flux_jacobian(C, q).pw : nothing       # (W1.12 step 2) the wall pressure's derivatives over its whole stencil
    for (k, i) in enumerate(G.NIW+1:G.NIW+G.NIF)
        c = copy(cp); c[k] += hc; rp = trans_of(C, xm, ym, c; ncrit=ncrit, mach=mach); c[k] -= 2hc; rm = trans_of(C, xm, ym, c; ncrit=ncrit, mach=mach)
        d = ((rp.upper - rm.upper) / (2hc), (rp.lower - rm.lower) / (2hc))
        (d[1] == 0 && d[2] == 0) && continue
        if Dw !== nothing                                             # (wall keys) face k's pressure (trans_wall: the foil's faces, first in wall order)
            rows, vals = findnz(Dw[k, :])
            for m in 1:2, (r, v) in zip(rows, vals)
                V[r, m] += d[m] * v / P.qinf
            end
            continue
        end
        base = NQ * (i - 1)                                                   # cell (i, 1) is cell number i
        pr, _ = eos(P, Dn(q[1, i, 1], 1.0), Dn(q[4, i, 1], 0.0)); pa, _ = eos(P, Dn(q[1, i, 1], 0.0), Dn(q[4, i, 1], 1.0))
        for m in 1:2
            V[base+1, m] = d[m] * pr.d / P.qinf; V[base+4, m] = d[m] * pa.d / P.qinf
        end
    end
    V
end

"""The coupled adjoints of the functionals `names` (of cav_adjoint.jl) and of the two trips (:trip_upper, :trip_lower). Returns
(psi: coupled adjoints, plain: the adjoints with the trips held (functionals only), coef: psi~ . U per name, M2: the 2 x 2
Sherman-Morrison-Woodbury matrix I + U'Z, active: which trips follow the reading, normU, normV, res: the plain solves' residuals)."""
function adjoints_en(C::Cav, q::Array{Float64,3}; names=(:cl, :cd), wet=false, ncrit=9.0, mach=0.02, h=1e-3)
    J = jacobian(C, q); g = functional_gradients(C, q); N = size(J, 1)
    keep = wet ? [k for k in 1:N if (k - 1) % NQ + 1 != 4] : collect(1:N)       # wet: no vapour unknown, no vapour row (as adjoints)
    Jt = sparse(transpose(J[keep, keep])); F = direct_lu(Jt)
    sol(b) = (x = zeros(N); x[keep] = F \ b[keep]; x)
    t = (TRIP_UPPER[], TRIP_LOWER[]); act = [0.005 + 1e-9 < t[m] < 1.0 - 1e-9 for m in 1:2]
    U = en_dRdt(C, q; h=h); V = en_dtdq(C, q; ncrit=ncrit, mach=mach)
    for m in 1:2
        act[m] || (V[:, m] .= 0)
    end
    Z = hcat(sol(V[:, 1]), sol(V[:, 2])); M2 = [1.0 0.0; 0.0 1.0] .+ U' * Z
    couple(p) = p .- Z * (M2 \ (U' * p))
    plain = NamedTuple{names}(Tuple(sol(getfield(g, nm)) for nm in names))
    res = NamedTuple{names}(Tuple(norm(Jt * getfield(plain, nm)[keep] - getfield(g, nm)[keep]) / max(norm(getfield(g, nm)[keep]), 1e-300) for nm in names))
    every = (names..., :trip_upper, :trip_lower)
    psi = NamedTuple{every}((Tuple(couple(getfield(plain, nm)) for nm in names)..., couple(Z[:, 1]), couple(Z[:, 2])))
    coef = NamedTuple{every}(Tuple(U' * getfield(psi, nm) for nm in every))
    (psi=psi, plain=plain, coef=coef, M2=M2, active=act, normU=(norm(U[:, 1]), norm(U[:, 2])), normV=(norm(V[:, 1]), norm(V[:, 2])), res=res)
end

"""Derivatives along the displacement (vx, vy) of the section, per unit of its scale, with the trips following the reading: for each
functional and each trip (total: the coupled derivative; partial: at fixed flow and trips (functionals) or at fixed flow (trips);
frozen: the functional's derivative with the trips held, NaN for the trips). `a` is adjoints_en's result."""
function shape_derivative_en(C::Cav, q, a, vx, vy; h=1e-7, decay=0.5, ncrit=9.0, mach=0.02)
    Cp = on_mesh(C, displaced(C.G, h .* vx, h .* vy; decay)); Rp = residual(Cp, q); Fp = functionals(Cp, q); tp = trans_read(Cp, q; ncrit=ncrit, mach=mach)
    Cm = on_mesh(C, displaced(C.G, -h .* vx, -h .* vy; decay)); Rm = residual(Cm, q); Fm = functionals(Cm, q); tm = trans_read(Cm, q; ncrit=ncrit, mach=mach)
    dR = vec(Rp .- Rm) ./ (2h); dtW = [a.active[1] ? (tp.upper - tm.upper) / (2h) : 0.0, a.active[2] ? (tp.lower - tm.lower) / (2h) : 0.0]
    part(nm) = nm === :trip_upper ? dtW[1] : nm === :trip_lower ? dtW[2] : (getfield(Fp, nm) - getfield(Fm, nm)) / (2h)
    NamedTuple{keys(a.psi)}(Tuple((total=part(nm) - dot(getfield(a.psi, nm), dR) - dot(getfield(a.coef, nm), dtW), partial=part(nm),
        frozen=haskey(a.plain, nm) ? part(nm) - dot(getfield(a.plain, nm), dR) : NaN) for nm in keys(a.psi)))
end
