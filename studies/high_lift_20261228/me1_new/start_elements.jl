# =====================================================================================================================
# start_elements.jl -- THE LIFTING POTENTIAL START OF SEVERAL ELEMENTS (29 Dec 2026; for a HybridBlocks mesh).
#
# One vortex inside every element. The projection is linear in their circulations, so one projection without any and one for each
# give the flow for all; the circulations make the flow leave every trailing edge with the same velocity on both sides (least squares over a
# few pairs of cells behind each edge), as lifting_circulation does for one section. The far field carries their sum.
# =====================================================================================================================
"What the start needs of an element: the pairs of cells behind its trailing edge (one edge height or more downstream), a point inside it, its wall cells."
function mesh_elements(b::HybridBlocks; nk::Integer=4)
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
        cand = filter(inside, vec(cand)); isempty(cand) && throw(ArgumentError("mesh_elements: no point found inside an element"))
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
        cfg.turbulence === :sst && init_turbulence!(s, m, bc, cfg; work); project_start!(s, m, bc, cfg; work)
    end
    pr = reduce(vcat, [e.pairs for e in el]); w = reduce(vcat, [fill(1/length(e.pairs), length(e.pairs)) for e in el])
    function jumps(G); start!(st, G); u = _host(lev(st.ux, 1)); v = _host(lev(st.uy, 1)); [[(u[a] - u[b]) for (a, b) in pr]; [(v[a] - v[b]) for (a, b) in pr]]; end
    d0 = jumps(zeros(n)); D = reduce(hcat, [jumps([Float64(k == q) for q in 1:n]) .- d0 for k in 1:n]); W = Diagonal([w; w])
    G = -((D'*W*D) \ (D'*W*d0)); start!(st, G); G
end
