# Adjoint sensitivities of the port (programme of 24 Nov 2026: the optimiser's foundation). At a converged state q of
# R(q, X) = 0 (X: the mesh nodes), for a functional F(q, X):
#     J^T psi = (dF/dq)^T,      dF/de = dF/de|q - psi . dR/de|q
# with J = dR/dq the exact Jacobian of cav_lin.jl (one factorisation serves every functional), and the two partial
# derivatives at fixed q, along a displacement of the section, by central differences of F and R on the displaced mesh.
# The mesh follows the outline: the displacement of a wall node decays along its grid line (cubic, zero beyond `decay`).
# Functionals: lift and drag coefficients, the vapour volume, and the smooth minimum of the wall pressure coefficient
# (Kreisselmeier-Steinhauser, sharpness KS_BETA): the cavitation-inception margin is sigma + Cp_min.
include(joinpath(@__DIR__, "cav_lin.jl"))

const KS_BETA = Ref(60.0)
"Force on the body from foil cell i (first row) and its wall pressure; generic in the number type of the state."
@inline function wall_cell(G::Geo, P::Par, i, r, u, v, a)
    sx, sy = G.Sjx[i, 1], G.Sjy[i, 1]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; d1 = 0.5 * G.vol[i, 1] / sm
    p, _ = eos(P, r, a); g = r * molnu(P, r, a, p) * sm / d1; un = u * nx + v * ny
    -(p * sx - g * (u + un * nx / 3)), -(p * sy - g * (v + un * ny / 3)), p, sm
end
"""Force on the body from the wall face (sx, sy) (area vector into its cell) of cell (i, j), and the wall pressure: the C+H mesh's wall faces
(cav_lin.jl ch_rows, G.walls: the foil's and the base's); the same arithmetic as wall_cell."""
@inline function wall_face(G::Geo, P::Par, i, j, sx, sy, r, u, v, a)
    sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; d1 = 0.5 * G.vol[i, j] / sm
    p, _ = eos(P, r, a); g = r * molnu(P, r, a, p) * sm / d1; un = u * nx + v * ny
    -(p * sx - g * (u + un * nx / 3)), -(p * sy - g * (v + un * ny / 3)), p, sm
end
"Wall pressure coefficients of the foil cells and their surface lengths (C+H: of every wall face, the foil's first in their usual order, then the base's)."
function wall_cp(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; cps = Float64[]; sms = Float64[]
    if wall_keys()                                                 # (W1.12 step 2, cav_lin.jl wall_keys) the residual's own wall pressure
        wf = wall_fluxes(C, q); return [(wf.pw[k] - P.pref) / P.qinf for k in eachindex(wf.pw)], wf.sm
    end
    if G.NH > 0
        for (i, j, sx, sy) in G.walls
            _, _, p, sm = wall_face(G, P, i, j, sx, sy, q[1, i, j], q[2, i, j], q[3, i, j], q[4, i, j]); push!(cps, (p - P.pref) / P.qinf); push!(sms, sm)
        end
        return cps, sms
    end
    for i in G.NIW+1:G.NIW+G.NIF
        _, _, p, sm = wall_cell(G, P, i, q[1, i, 1], q[2, i, 1], q[3, i, 1], q[4, i, 1]); push!(cps, (p - P.pref) / P.qinf); push!(sms, sm)
    end
    cps, sms
end
"""(W1.12 step 2: under a wall key, cav_lin.jl wall_keys) The wall part of the functionals from the residual's own wall fluxes (wall_fluxes):
(cl, cd, cpmin, cpmin_hard), the same discrete force as `loads` (the same faces, summed in the same order) and the same wall pressure
as the residual. Generic in the state's number type: with dual numbers it gives each one's directional derivative."""
function wall_functionals(C::Cav, q::Array{T,3}) where {T}
    P = C.P; b = KS_BETA[]; wf = wall_fluxes(C, q); fx = zero(T); fy = zero(T)
    for k in eachindex(wf.fx); fx += wf.fx[k]; fy += wf.fy[k]; end
    cps = [(wf.pw[k] - P.pref) / P.qinf for k in eachindex(wf.pw)]; sms = wf.sm
    hard = minimum(cps); stot = sum(sms); S = sum(sms[k] / stot * exp(-b * (cps[k] - hard)) for k in eachindex(cps))
    ca, sa = cosd(P.alpha_deg), sind(P.alpha_deg)
    (cl=(-fx * sa + fy * ca) / P.qinf, cd=(fx * ca + fy * sa) / P.qinf, cpmin=hard - log(S) / b, cpmin_hard=hard)
end
"The functionals of a state: (cl, cd, vapour, cpmin, cpmin_hard)."
function functionals(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; fx = 0.0; fy = 0.0; b = KS_BETA[]
    if wall_keys()                                                 # (W1.12 step 2) the wall part as the residual has it; the vapour as below
        w = wall_functionals(C, q); vap = 0.0
        for j in 1:G.NJ, i in 1:G.NI
            q[4, i, j] > 0 || continue
            p, _ = eos(P, q[1, i, j], q[4, i, j]); vap += void(P, p, q[4, i, j]) * G.vol[i, j]
        end
        return (cl=w.cl, cd=w.cd, vapour=vap, cpmin=w.cpmin, cpmin_hard=w.cpmin_hard)
    end
    if G.NH > 0                                                    # C+H: every wall face (the foil's and the base's)
        for (i, j, sx, sy) in G.walls
            ax, ay, _, _ = wall_face(G, P, i, j, sx, sy, q[1, i, j], q[2, i, j], q[3, i, j], q[4, i, j]); fx += ax; fy += ay
        end
    end
    for i in (G.NH > 0 ? (1:0) : (G.NIW+1:G.NIW+G.NIF))
        ax, ay, _, _ = wall_cell(G, P, i, q[1, i, 1], q[2, i, 1], q[3, i, 1], q[4, i, 1]); fx += ax; fy += ay
    end
    cps, sms = wall_cp(C, q); hard = minimum(cps); stot = sum(sms); S = sum(sms[k] / stot * exp(-b * (cps[k] - hard)) for k in eachindex(cps))
    vap = 0.0
    for j in 1:G.NJ, i in 1:G.NI
        q[4, i, j] > 0 || continue
        p, _ = eos(P, q[1, i, j], q[4, i, j]); vap += void(P, p, q[4, i, j]) * G.vol[i, j]
    end
    ca, sa = cosd(P.alpha_deg), sind(P.alpha_deg)
    (cl=(-fx * sa + fy * ca) / P.qinf, cd=(fx * ca + fy * sa) / P.qinf, vapour=vap, cpmin=hard - log(S) / b, cpmin_hard=hard)
end
"dF/dq of the functionals (vectors over the unknowns m + NQ (cell - 1)), by dual numbers cell by cell."
function functional_gradients(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; n = ncell(C); N = NQ * n; gcl = zeros(N); gcd = zeros(N); gvap = zeros(N); gcp = zeros(N)
    ca, sa = cosd(P.alpha_deg), sind(P.alpha_deg); b = KS_BETA[]
    cps, sms = wall_cp(C, q); hard = minimum(cps); stot = sum(sms); wts = [sms[k] / stot * exp(-b * (cps[k] - hard)) for k in eachindex(cps)]; S = sum(wts)
    if wall_keys()                                                 # (W1.12 step 2) the residual's own wall fluxes, their whole stencil
        D = wall_flux_jacobian(C, q); sx_ = vec(sum(D.fx; dims=1)); sy_ = vec(sum(D.fy; dims=1))
        gcl .= (-sx_ .* sa .+ sy_ .* ca) ./ P.qinf; gcd .= (sx_ .* ca .+ sy_ .* sa) ./ P.qinf
        gcp .= (transpose(D.pw) * (wts ./ S)) ./ P.qinf
    end
    if G.NH > 0 && !wall_keys()                                    # C+H: every wall face (wall_cp's order); cell (i, j) is cell number i + NI (j - 1)
        for (k, (i, j, sx, sy)) in enumerate(G.walls)
            base = NQ * ((i + G.NI * (j - 1)) - 1); st = (q[1, i, j], q[2, i, j], q[3, i, j], q[4, i, j])
            for m in 1:4
                ax, ay, p, _ = wall_face(G, P, i, j, sx, sy, ntuple(l -> Dn(st[l], l == m ? 1.0 : 0.0), 4)...)
                gcl[base+m] += (-ax.d * sa + ay.d * ca) / P.qinf; gcd[base+m] += (ax.d * ca + ay.d * sa) / P.qinf
                gcp[base+m] += wts[k] / S * p.d / P.qinf
            end
        end
    end
    for (k, i) in enumerate((G.NH > 0 || wall_keys()) ? (1:0) : (G.NIW+1:G.NIW+G.NIF))
        base = NQ * (i - 1); st = (q[1, i, 1], q[2, i, 1], q[3, i, 1], q[4, i, 1])          # cell (i, 1) is cell number i
        for m in 1:4
            ax, ay, p, _ = wall_cell(G, P, i, ntuple(l -> Dn(st[l], l == m ? 1.0 : 0.0), 4)...)
            gcl[base+m] = (-ax.d * sa + ay.d * ca) / P.qinf; gcd[base+m] = (ax.d * ca + ay.d * sa) / P.qinf
            gcp[base+m] = wts[k] / S * p.d / P.qinf
        end
    end
    for j in 1:G.NJ, i in 1:G.NI
        q[4, i, j] > 0 || continue
        base = NQ * ((i + G.NI * (j - 1)) - 1)
        for (m, r, a) in ((1, Dn(q[1, i, j], 1.0), Dn(q[4, i, j], 0.0)), (4, Dn(q[1, i, j], 0.0), Dn(q[4, i, j], 1.0)))
            p, _ = eos(P, r, a); gvap[base+m] = void(P, p, a).d * G.vol[i, j]
        end
    end
    (cl=gcl, cd=gcd, vapour=gvap, cpmin=gcp)
end
"""Opt-in (cav_lin.jl LSOLVE: run_case.jl key lsolve=reuse|reusemf [lsatol=<tol>]; 10 Dec 2026, cross-transfer plan item T1): the adjoint
systems J^T psi = g by GMRES on the assembled J^T, right-preconditioned by the TRANSPOSE of the factorisation newton! kept (LS_KEEP: at
the end of a converged march it is that of a pseudo-time matrix J + M / dtau at a CFL number of 1e4 to 1e5, a few steps old), to a
relative residual of lsatol (1e-12) for each functional; nothing (the caller factorises J^T) when no kept factorisation fits the
system or any solve misses. Returns the solutions on the solved rows, or nothing."""
function adjoint_reuse(Jt, g, names, keep)
    LSOLVE[] === :direct && return nothing
    K = LS_KEEP[]; (K isa LSKeep && ls_fits(K, length(keep))) || return nothing
    w = ones(length(keep)); xs = Vector{Float64}[]; its = Int[]; t = time(); aabs = abs.(Jt)
    for nm in names
        x, it, ok = ls_gmres(LSMat(Jt), getfield(g, nm)[keep], K.F, w; tol=LS_ATOL[], maxit=LS_ITS[], tr=true, aabs)
        ok || (@printf("adjoint: GMRES with the kept factorisation (transposed) missed %.1e for %s in %d iterations; J^T factorised\n", LS_ATOL[], nm, it); return nothing)
        push!(xs, x); push!(its, it)
    end
    @printf("adjoint: GMRES with the kept factorisation (transposed) to %.1e: %s iterations, %.1f s\n", LS_ATOL[], join(its, ", "), time() - t)
    xs
end
"The adjoint vectors of the functionals: one factorisation of J^T, one solve each; and the relative residuals of the solves."
function adjoints(C::Cav, q::Array{Float64,3}; names=(:cl, :cd, :vapour, :cpmin), wet=false)
    J = jacobian(C, q); g = functional_gradients(C, q)
    # wet: the wetted mode of newton! (the composition held: no vapour unknown, no vapour row); the adjoint is zero there
    keep = wet ? [k for k in 1:size(J, 1) if (k - 1) % NQ + 1 != 4] : collect(1:size(J, 1))
    Jt = sparse(transpose(J[keep, keep]))
    xs = adjoint_reuse(Jt, g, names, keep)                        # (lsolve: GMRES with the march's kept factorisation; nothing otherwise)
    psi = if xs === nothing
        F = direct_lu(Jt)
        sol = b -> (x = zeros(size(J, 1)); x[keep] = F \ b[keep]; x)
        NamedTuple{names}(Tuple(sol(getfield(g, nm)) for nm in names))
    else
        NamedTuple{names}(Tuple((x = zeros(size(J, 1)); x[keep] = xs[k]; x) for k in eachindex(names)))
    end
    res = NamedTuple{names}(Tuple(norm(Jt * getfield(psi, nm)[keep] - getfield(g, nm)[keep]) / max(norm(getfield(g, nm)[keep]), 1e-300) for nm in names))
    psi, res
end

"The mesh with the foil's wall nodes displaced by (vx, vy) (length NIF + 1, wall nodes NIW+1 .. NIW+NIF+1; the two trailing-edge entries must be zero)."
function displaced(G::Geo, vx, vy; decay=0.5)
    (vx[1] == 0 && vy[1] == 0 && vx[end] == 0 && vy[end] == 0) || error("the trailing edge is held")
    X = copy(G.X); Y = copy(G.Y); jw = wall_row(G)                 # (C+H: the wall nodes are row NH + 1; the base and the dummies' nodes stay)
    for (m, i) in enumerate(G.NIW+1:G.NIW+G.NIF+1)
        (vx[m] == 0 && vy[m] == 0) && continue
        sd = 0.0
        for j in jw:G.NJ+1
            j > jw && (sd += hypot(G.X[i, j] - G.X[i, j-1], G.Y[i, j] - G.Y[i, j-1]))
            t = min(sd / decay, 1.0); w = 1 - 3t^2 + 2t^3
            X[i, j] += vx[m] * w; Y[i, j] += vy[m] * w
        end
    end
    Geo(X, Y, G.NIW, G.NIF, G.kind)
end
"The same solver on another mesh of the same size (the work arrays and the colouring are shared)."
on_mesh(C::Cav, G::Geo) = Cav(G, C.P, C.wf, C.wd, C.plan)
"Coordinates of the foil's wall nodes and the unit normals there pointing into the fluid."
function wall_nodes(G::Geo)
    jw = wall_row(G); r = G.NIW+1:G.NIW+G.NIF+1; x = G.X[r, jw]; y = G.Y[r, jw]; n = length(x); nx = zeros(n); ny = zeros(n)   # (C+H: the wall row NH + 1)
    for m in 1:n
        a = max(m - 1, 1); b = min(m + 1, n); tx = x[b] - x[a]; ty = y[b] - y[a]; l = hypot(tx, ty)
        nx[m] = -ty / l; ny[m] = tx / l
    end
    # orientation: the normal must point from the wall towards the centre of the first cell
    m = n ÷ 2; i = G.NIW + m; s = (G.xc[i, jw] - x[m]) * nx[m] + (G.yc[i, jw] - y[m]) * ny[m]
    s < 0 && (nx .= .-nx; ny .= .-ny)
    x, y, nx, ny
end
"A Hicks-Henne bump of unit height along the wall normal: centre xb, exponent t, on the :upper or :lower side."
function bump(G::Geo, xb, side; t=4.0)
    x, y, nx, ny = wall_nodes(G); ile = argmin(x); n = length(x); vx = zeros(n); vy = zeros(n)
    for m in 2:n-1
        ((side === :upper) == (m > ile)) || continue
        xx = x[m]; (0 < xx < 1) || continue
        h = sin(pi * xx^(log(0.5) / log(xb)))^t; vx[m] = h * nx[m]; vy[m] = h * ny[m]
    end
    vx, vy
end
"Derivatives of the functionals along the displacement (vx, vy), per unit of its scale: the adjoint's total and the part at fixed q."
function shape_derivative(C::Cav, q, psi, vx, vy; h=1e-7, decay=0.5)       # h=1e-6 jumped over switches of the equations: 3 % of the lift's derivative on a small mesh
    Cp = on_mesh(C, displaced(C.G, h .* vx, h .* vy; decay)); Rp = residual(Cp, q); Fp = functionals(Cp, q)
    Cm = on_mesh(C, displaced(C.G, -h .* vx, -h .* vy; decay)); Rm = residual(Cm, q); Fm = functionals(Cm, q)
    dR = vec(Rp .- Rm) ./ (2h)
    NamedTuple{keys(psi)}(Tuple((total=(getfield(Fp, nm) - getfield(Fm, nm)) / (2h) - dot(getfield(psi, nm), dR), partial=(getfield(Fp, nm) - getfield(Fm, nm)) / (2h)) for nm in keys(psi)))
end
