# Carry a saved state to another mesh of the same tunnel and section (mesh sequencing, mesh-refinement studies). The result is
# an initial guess, not a solution.
#   - Cells over the foil within `wall` chords of it (second version, 24 Nov 2026) are mapped in WALL coordinates: the old
#     column whose wall face is nearest to the new column's wall face, and in it the two rows that bracket the new cell's wall
#     distance (linear in the wall distance; k and omega in their logarithms). Below the old first cell centre the viscous
#     sublayer's shapes: velocity falling linearly to the wall, k as the square of the wall distance, omega as its inverse
#     square. Reason: where the two meshes draw the surface differently (a nose drawn as a polygon against a resolved one),
#     the nearest old cell centre of a new wall cell is an old cell of the second to sixth row, or one inside the other
#     outline; the first version gave wall cells at the nose 0.5 to 1.1 of the free-stream speed and an omega 30 to 300 times
#     too low, and the solve never recovered (m2_wet_b, m2_wet_c).
#   - Every other cell takes the nearest old cell centre's state, corrected to first order with that cell's least-squares
#     gradient and kept within the values of the cell and its four neighbours.
#   julia --startup-file=no --threads=8 --project=src interp_state.jl <from tag> <new tag> [wall=0.1] [mesh keys of run_case.jl]
include(joinpath(@__DIR__, "cav_lin.jl"))
src, tag = ARGS[1], ARGS[2]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[3:end])
S = deserialize(joinpath(RESULTS, src, "state.jls")); P = S.par; Gs = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); qs = S.q
haskey(kv, "alpha") || (kv["alpha"] = string(P.alpha_deg)); G = mesh_from_keys(kv); wallzone = parse(Float64, get(kv, "wall", "0.1"))
NIs, NJs = Gs.NI, Gs.NJ; NI, NJ = G.NI, G.NJ
# least-squares gradients of the six unknowns on the old mesh (interior neighbours, as the residual's reconstruction)
grad = zeros(2, NQ, NIs, NJs); lo = copy(qs); hi = copy(qs)
Threads.@threads for j in 1:NJs
    for i in 1:NIs
        a11 = a12 = a22 = 0.0; b = zeros(2, NQ)
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            ii = i + di; jj = j + dj; (1 <= ii <= NIs && 1 <= jj <= NJs) || continue
            dx = Gs.xc[ii, jj] - Gs.xc[i, j]; dy = Gs.yc[ii, jj] - Gs.yc[i, j]; w = 1 / (dx * dx + dy * dy)
            a11 += w * dx * dx; a12 += w * dx * dy; a22 += w * dy * dy
            for m in 1:NQ
                e = qs[m, ii, jj] - qs[m, i, j]; b[1, m] += w * dx * e; b[2, m] += w * dy * e
                lo[m, i, j] = min(lo[m, i, j], qs[m, ii, jj]); hi[m, i, j] = max(hi[m, i, j], qs[m, ii, jj])
            end
        end
        det = a11 * a22 - a12 * a12
        for m in 1:NQ; grad[1, m, i, j] = (a22 * b[1, m] - a12 * b[2, m]) / det; grad[2, m, i, j] = (a11 * b[2, m] - a12 * b[1, m]) / det; end
    end
end
# the old column of each new foil column: the nearest wall-face midpoint, on the same side aft of mid-chord (the two sides are close at the trailing edge)
mid(Gx, i) = (0.5 * (Gx.X[i, 1] + Gx.X[i+1, 1]), 0.5 * (Gx.Y[i, 1] + Gx.Y[i+1, 1]))
foils_ = Gs.NIW+1:Gs.NIW+Gs.NIF; iles = argmin([Gs.X[i, 1] for i in Gs.NIW+1:Gs.NIW+Gs.NIF+1]) + Gs.NIW; ilen = argmin([G.X[i, 1] for i in G.NIW+1:G.NIW+G.NIF+1]) + G.NIW
colof = zeros(Int, NI)
for i in G.NIW+1:G.NIW+G.NIF
    x, y = mid(G, i); best = Inf
    for ic in foils_
        xs_, ys_ = mid(Gs, ic); (x > 0.5 && ((i >= ilen) != (ic >= iles))) && continue
        d = (xs_ - x)^2 + (ys_ - y)^2; d < best && (best = d; colof[i] = ic)
    end
end
q = zeros(NQ, NI, NJ); xs = vec(Gs.xc); ys = vec(Gs.yc); nwall = Threads.Atomic{Int}(0); nsub = Threads.Atomic{Int}(0)
Threads.@threads for j in 1:NJ
    for i in 1:NI
        d = G.wd[i, j]; ic = colof[i]
        if ic > 0 && d <= wallzone && d <= Gs.wd[ic, NJs]
            Threads.atomic_add!(nwall, 1)
            if d < Gs.wd[ic, 1]                                            # below the old first centre: the sublayer's shapes
                f = d / Gs.wd[ic, 1]; Threads.atomic_add!(nsub, 1)
                q[1, i, j] = qs[1, ic, 1]; q[2, i, j] = qs[2, ic, 1] * f; q[3, i, j] = qs[3, ic, 1] * f; q[4, i, j] = qs[4, ic, 1]
                q[5, i, j] = max(qs[5, ic, 1] * f * f, 1e-14); q[6, i, j] = qs[6, ic, 1] / (f * f)
            else
                j0 = 1; while j0 < NJs - 1 && Gs.wd[ic, j0+1] <= d; j0 += 1; end
                t = (d - Gs.wd[ic, j0]) / (Gs.wd[ic, j0+1] - Gs.wd[ic, j0])
                for m in 1:4; q[m, i, j] = (1 - t) * qs[m, ic, j0] + t * qs[m, ic, j0+1]; end
                for m in 5:6; q[m, i, j] = exp((1 - t) * log(max(qs[m, ic, j0], 1e-300)) + t * log(max(qs[m, ic, j0+1], 1e-300))); end
            end
        else
            x, y = G.xc[i, j], G.yc[i, j]; best = Inf; cb = 0
            @inbounds for c in eachindex(xs)
                dd = (xs[c] - x)^2 + (ys[c] - y)^2; dd < best && (best = dd; cb = c)
            end
            i2, j2 = Tuple(CartesianIndices((NIs, NJs))[cb])
            for m in 1:NQ
                q[m, i, j] = clamp(qs[m, i2, j2] + grad[1, m, i2, j2] * (x - xs[cb]) + grad[2, m, i2, j2] * (y - ys[cb]), lo[m, i2, j2], hi[m, i2, j2])
            end
        end
        q[4, i, j] = clamp(q[4, i, j], 0.0, 1.0); q[5, i, j] = max(q[5, i, j], 1e-14); q[6, i, j] = max(q[6, i, j], 1e-8)
    end
end
# turn=1 (24 Nov 2026): the new mesh is for another incidence (key alpha; the section keeps its frame, the stream and the tunnel
# turn): the velocity of every cell is turned by the change of incidence, fully beyond `wall` chords of the foil and not at
# all at the wall (linear in the wall distance between), so the far field of the guess is the new free stream and the boundary
# layer keeps its direction along the wall
if parse(Float64, get(kv, "turn", "0")) > 0
    da = deg2rad(parse(Float64, kv["alpha"]) - P.alpha_deg)
    for j in 1:NJ, i in 1:NI
        th = da * clamp(G.wd[i, j] / wallzone, 0.0, 1.0); c, s = cos(th), sin(th); u0, v0 = q[2, i, j], q[3, i, j]
        q[2, i, j] = c * u0 - s * v0; q[3, i, j] = s * u0 + c * v0
    end
    @printf("velocity turned by %+.3f deg beyond %.2f chord of the foil (the change of incidence)\n", rad2deg(da), wallzone)
end
C = Cav(G, P); L = loads(C, q); out = joinpath(RESULTS, tag); mkpath(out)
foreach(println, apply_options!(saved_options(S))); r = norms(C, residual(C, q)) ./ reference(C)
wall_keys() && (L = loads(C, q))                                        # (W1.12 step 2, cav_lin.jl wall_keys) the guess's loads from its residual's own wall fluxes
serialize(joinpath(out, "state.jls"), (; q, par=P, X=G.X, Y=G.Y, NIW=G.NIW, NIF=G.NIF, kind=G.kind, loads=L, hist=Float64[], args=vcat([tag], ARGS[3:end], ["from=" * src])))
@printf("%s (%d x %d) -> %s (%d x %d): %d cells mapped in wall coordinates (%d below the old first wall centre); loads of the guess C_L %.5f C_D %.6f vapour %.3e (source: %.5f %.6f %.3e); residual over the reference %.2e\n",
    src, NIs, NJs, tag, NI, NJ, nwall[], nsub[], L.cl, L.cd, L.vapour, S.loads.cl, S.loads.cd, S.loads.vapour, maximum(r))
