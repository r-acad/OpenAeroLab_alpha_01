# =====================================================================================================================
# mesh_hybrid.jl -- A MESH OF WALL BLOCKS AND FREE FOUR-SIDED CELLS (29 Dec 2026; opt-in: only a HybridBlocks makes one).
#
# Round every section a C block (its wall rows and a short wake strip, with the wake cut inside it, or with the strip of cells behind a
# thick trailing edge), and between their outer edges and the far field cells of four sides in any arrangement. Every cell keeps four faces, so the assembly, the coupled
# solve and the line sweeps are the C-mesh's. The first block's cells come first, numbered as a C-mesh numbers them:
# everything that reads the wall or the wake of a single section works on it as before.
#
# LINES. The free cells get their j and i lines by walking through opposite sides; each cell is on one line of each family.
# Lines that do not touch are chained into one of up to the length of the blocks' lines (the solvers work best on lines of
# equal length); between two chained parts there is no face (index 0) and no coupling.
# =====================================================================================================================

function HybridBlocks(label::AbstractString, c::Vector{CBlocks}, xn::Vector{Float64}, yn::Vector{Float64}, cells, far)
    all(b -> b.NS == 0 || (b.NIs == b.NIW && size(b.Xs) == (b.NIs + 1, b.NS + 1)), c) || throw(ArgumentError("HybridBlocks: a strip needs as many columns as the wake"))
    HybridBlocks(String(label), c, xn, yn, cells, far, (h64(reduce(vcat, [vec(b.X) for b in c])), h64(reduce(vcat, [vec(b.Y) for b in c])), h64(xn), h64(yn)))
end

"The blocks cut from node arrays: (X, Y, NIW) with the wake cut between the first and the last NIW columns, or the strip (Xs, Ys) there."
hybrid_cblock(X::Matrix{Float64}, Y::Matrix{Float64}, NIW::Integer, Xs=zeros(0, 0), Ys=zeros(0, 0); label="block") =
    CBlocks(label, size(X, 1) - 1, size(X, 2) - 1, NIW, size(X, 1) - 1 - 2NIW, X, Y, fill(OUTER_FARFIELD, size(X, 1) - 1), max(size(Xs, 1) - 1, 0), max(size(Xs, 2) - 1, 0), Xs, Ys, 0,
            (h64(X), h64(Y), isempty(Xs) ? "" : h64(Xs), isempty(Ys) ? "" : h64(Ys)))

function _topo_hybrid(b::HybridBlocks)
    nnb = sum((c.NI + 1)*(c.NJ + 1) + length(c.Xs) for c in b.c); ncb = sum(c.NI*c.NJ + c.NIs*c.NS for c in b.c); nq = length(b.cells)
    t = _Topo(nnb + length(b.xn), ncb + nq); t.xn[nnb+1:end] = b.xn; t.yn[nnb+1:end] = b.yn
    canon = collect(1:nnb+length(b.xn)); edge = Dict{NTuple{2,Int},NTuple{4,Int}}()       # an open side: its cell, slot and nodes in the cell's order
    ek(a, d) = (p = canon[a]; q = canon[d]; p < q ? (p, q) : (q, p)); no = 0; co = 0
    for c in b.c
        NI, NJ, NIW, NIF = c.NI, c.NJ, c.NIW, c.NIF; n(i, j) = no + (i - 1)*(NJ + 1) + j; k(i, j) = co + (i - 1)*NJ + j
        for i in 1:NI+1, j in 1:NJ+1; t.xn[n(i, j)] = c.X[i, j]; t.yn[n(i, j)] = c.Y[i, j]; end
        NIs, NS = c.NIs, c.NS; strip = NS > 0; first1 = co == 0; ns(st, js) = no + (NI + 1)*(NJ + 1) + (st - 1)*(NS + 1) + js; s(st, js) = co + NI*NJ + (st - 1)*NS + js
        if strip
            for st in 1:NIs+1, js in 1:NS+1; t.xn[ns(st, js)] = c.Xs[st, js]; t.yn[ns(st, js)] = c.Ys[st, js]; end
            for st in 1:NIs+1; canon[ns(st, 1)] = n(NIW + 2 - st, 1); canon[ns(st, NS+1)] = n(NIW + NIF + st, 1); end
            for st in 1:NIs, js in 1:NS
                q = s(st, js); t.cnode[:, q] .= (ns(st, js), ns(st+1, js), ns(st+1, js+1), ns(st, js+1)); t.cblk[q] = first1 ? 0x01 : 0x02; t.ci[q] = st; t.cj[q] = js
            end
        else
            for i in 1:NIW; canon[n(i, 1)] = n(NI + 2 - i, 1); end                        # the two sides of the wake cut
        end
        for i in 1:NI, j in 1:NJ
            q = k(i, j); t.cnode[:, q] .= (n(i, j), n(i+1, j), n(i+1, j+1), n(i, j+1)); t.cblk[q] = co == 0 ? 0x00 : 0x02; t.ci[q] = i; t.cj[q] = j
        end
        for j in 1:NJ, i in 2:NI; _iface!(t, k(i-1, j), k(i, j), n(i, j), n(i, j+1), FT_CI, 2, 1); end
        for j in 2:NJ, i in 1:NI; _iface!(t, k(i, j-1), k(i, j), n(i+1, j), n(i, j), FT_CJ, 4, 3); end
        if strip
            for st in 1:NIW
                _iface!(t, k(NIW+1-st, 1), s(st, 1), ns(st+1, 1), ns(st, 1), FT_IF, 3, 3; st=first1 ? st : 0); _iface!(t, s(st, NS), k(NIW+NIF+st, 1), ns(st+1, NS+1), ns(st, NS+1), FT_IF, 4, 3; st=first1 ? -st : 0)
            end
            for js in 1:NS, st in 2:NIs; _iface!(t, s(st-1, js), s(st, js), ns(st, js), ns(st, js+1), FT_SI, 2, 1); end
            for js in 2:NS, st in 1:NIs; _iface!(t, s(st, js-1), s(st, js), ns(st+1, js), ns(st, js), FT_SJ, 4, 3); end
            for js in 1:NS; _bface!(t, s(1, js), ns(1, js+1), ns(1, js), BT_BASE, 1; st=js); edge[ek(ns(NIs+1, js), ns(NIs+1, js+1))] = (s(NIs, js), 2, ns(NIs+1, js), ns(NIs+1, js+1)); end
        else
            for i in 1:NIW; _iface!(t, k(NI+1-i, 1), k(i, 1), n(i+1, 1), n(i, 1), FT_CUT, 3, 3; st=i); end
        end
        for i in NIW+1:NIW+NIF; _bface!(t, k(i, 1), n(i, 1), n(i+1, 1), BT_FOIL, 3; st=i-NIW); end
        for i in 1:NI; edge[ek(n(i, NJ+1), n(i+1, NJ+1))] = (k(i, NJ), 4, n(i+1, NJ+1), n(i, NJ+1)); end
        for j in 1:NJ
            edge[ek(n(1, j), n(1, j+1))] = (k(1, j), 1, n(1, j+1), n(1, j)); edge[ek(n(NI+1, j), n(NI+1, j+1))] = (k(NI, j), 2, n(NI+1, j), n(NI+1, j+1))
        end
        for i in 1:NIW; push!(t.jlines, Int32[[k(NI+1-i, j) for j in NJ:-1:1]; [s(NIW+1-i, js) for js in NS:-1:1]; [k(i, j) for j in 1:NJ]]); push!(t.jcyc, false); end
        for i in NIW+1:NIW+NIF; push!(t.jlines, Int32[k(i, j) for j in 1:NJ]); push!(t.jcyc, false); end
        for j in 1:NJ; push!(t.ilines, Int32[k(i, j) for i in 1:NI]); push!(t.icyc, false); end
        for js in 1:NS; push!(t.ilines, Int32[s(st, js) for st in 1:NIs]); push!(t.icyc, false); end
        append!(t.corner_nodes, Int32[n(NIW+1, 1), n(NIW+NIF+1, 1)])
        no += (NI + 1)*(NJ + 1) + length(c.Xs); co += NI*NJ + NIs*NS
    end
    nbr = zeros(Int, 4, nq); from = NTuple{2,Int}[]                                       # the free cells' neighbours by slot; the sides on a block (cell, slot)
    for (m, v) in enumerate(b.cells)
        q = ncb + m; t.cnode[:, q] .= v; t.cblk[q] = 0x03; t.ci[q] = m; t.cj[q] = 1
        for (s, a, d) in ((3, v[1], v[2]), (2, v[2], v[3]), (4, v[3], v[4]), (1, v[4], v[1]))
            e = ek(a, d); o = get(edge, e, nothing)
            if o === nothing
                edge[e] = (q, s, a, d)
            else
                _iface!(t, o[1], q, o[3], o[4], o[1] > ncb ? FT_BI : FT_IF, o[2], s); delete!(edge, e)
                nbr[s, m] = o[1]; o[1] > ncb ? (nbr[o[2], o[1]-ncb] = q) : push!(from, (m, s))
            end
        end
    end
    for f in b.far
        o = get(edge, ek(f...), nothing); o === nothing && throw(ArgumentError("HybridBlocks: a far-field face belongs to no cell"))
        nx = t.yn[o[4]] - t.yn[o[3]]; ny = t.xn[o[3]] - t.xn[o[4]]                           # downstream (the outward normal within 60 degrees of x) the pressure is given, as at a C-mesh's outlet
        _bface!(t, o[1], o[3], o[4], nx > 0.5hypot(nx, ny) ? BT_OUTLET : BT_FAR, o[2]); delete!(edge, ek(f...))
    end
    isempty(edge) || throw(ArgumentError("HybridBlocks: $(length(edge)) sides of cells have no neighbour (the mesh does not fit together)"))
    j, i = _free_lines(nbr, ncb, from); Lj = maximum(2c.NJ + c.NS for c in b.c); Li = maximum(c.NI for c in b.c)
    for (segs, L, lines, cyc) in ((j, Lj, t.jlines, t.jcyc), (i, Li, t.ilines, t.icyc))
        for l in _chain_lines(segs, nbr, ncb, L); push!(lines, l); push!(cyc, false); end
    end
    t.wall_tags = any(c -> c.NS > 0, b.c) ? [BT_FOIL, BT_BASE] : [BT_FOIL]
    t
end

"The free cells' two families of lines, by walking through opposite sides: j lines from the blocks' edges first, then from any cell left; i lines through the other two sides."
function _free_lines(nbr::Matrix{Int}, ncb::Int, from)
    nq = size(nbr, 2); opp(s) = s <= 2 ? 3 - s : 7 - s; pair = zeros(Int8, nq); J = Vector{Int}[]; I = Vector{Int}[]
    slot(m, q) = (for s in 1:4; nbr[s, m] == q && return s; end; 0)
    function go!(L, m, s, taken!, free)                                                    # from cell m out through its side s
        while true
            q = nbr[s, m]; q > ncb || return; w = q - ncb; e = slot(w, m + ncb); free(w, e) || return
            taken!(w, e); push!(L, w); m = w; s = opp(e)
        end
    end
    tj!(w, e) = (pair[w] = e <= 2 ? 1 : 2); fj(w, e) = pair[w] == 0
    for (m, s) in from; pair[m] == 0 || continue; tj!(m, s); L = [m]; go!(L, m, opp(s), tj!, fj); push!(J, L); end
    both!(L, m, a, tk!, fr) = (go!(L, m, a, tk!, fr); reverse!(L); go!(L, m, opp(a), tk!, fr))
    for m in 1:nq
        pair[m] == 0 || continue
        fr(s) = nbr[s, m] > ncb && pair[nbr[s, m]-ncb] == 0; a = fr(1) + fr(2) >= fr(3) + fr(4) ? 1 : 3
        tj!(m, a); L = [m]; both!(L, m, a, tj!, fj); push!(J, L)
    end
    seen = falses(nq); ti!(w, e) = (seen[w] = true); fi(w, e) = !seen[w] && (e <= 2 ? 1 : 2) != pair[w]
    for m in 1:nq; seen[m] && continue; seen[m] = true; L = [m]; both!(L, m, pair[m] == 1 ? 3 : 1, ti!, fi); push!(I, L); end
    J, I
end

"Chain lines that do not touch each other into lines of at most `Lmax` cells (longest first)."
function _chain_lines(segs::Vector{Vector{Int}}, nbr::Matrix{Int}, ncb::Int, Lmax::Int)
    parts = Vector{Int}[]; for s in segs, k in 1:Lmax:length(s); push!(parts, s[k:min(k+Lmax-1, end)]); end
    sort!(parts; by=length, rev=true, alg=Base.Sort.MergeSort); lo = zeros(Int, size(nbr, 2)); for (l, p) in enumerate(parts), m in p; lo[m] = l; end
    colour = zeros(Int, length(parts)); bins = Vector{Vector{Int32}}[]
    for (l, p) in enumerate(parts)
        used = Set(colour[lo[nbr[s, m]-ncb]] for m in p for s in 1:4 if nbr[s, m] > ncb && lo[nbr[s, m]-ncb] != l); c = 1; while c in used; c += 1; end
        colour[l] = c; c > length(bins) && push!(bins, Vector{Int32}[]); k = findfirst(b -> length(b) + length(p) <= Lmax, bins[c])
        k === nothing ? push!(bins[c], Int32.(p .+ ncb)) : append!(bins[c][k], Int32.(p .+ ncb))
    end
    reduce(vcat, bins; init=Vector{Int32}[])
end
