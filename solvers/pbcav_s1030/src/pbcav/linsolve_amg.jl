# =====================================================================================================================
# linsolve_amg.jl -- THE PRESSURE HIERARCHY OF A MESH WITHOUT ROWS AND COLUMNS (29 Dec 2026; used for a HybridBlocks mesh only).
#
# linsolve_mg.jl coarsens from line to line, which needs every line to lie between two others. On free cells the coarse unknowns are chosen
# from the matrix itself (classical algebraic multigrid: Ruge and Stuben 1987; the text's section numbers in Trottenberg, Oosterlee and Schuller
# 2001, A.7): strong couplings, the first pass of the coarse/fine split, a second pass so that every pair of strongly coupled fine cells shares a
# coarse one, the standard interpolation, cut to its largest weights. The first level is smoothed by the mesh's j lines, the others cell by cell in
# AMG_COLOURS colours: a graph that needs more keeps couplings inside a colour, and half their size is added to the smoother's diagonal, which keeps
# it convergent and symmetric (Baker, Falgout, Kolev and Yang, SIAM J. Sci. Comput. 33, 2011, the l1 smoothers).
# The levels, the cycle, its Float32 companion and the refresh are linsolve_mg.jl's: the interpolation is that of the first operator and stays, and
# the refresh recomputes the coarse operators with it.
# =====================================================================================================================
const AMG_THETA = 0.25          # a coupling is strong from this share of the row's largest
const AMG_TRUNC = 0.2           # interpolation weights below this share of the row's largest are dropped, the others scaled up
const AMG_PMAX = 8              # and at most this many a row
const AMG_COLOURS = 2           # colours of a level smoothed cell by cell
const AMG_COARSEST = 700        # cells of the coarsest level (a dense inverse)

"Per row the strongly coupled columns (couplings of the diagonal's sign do not count)."
function _strong(A::HCSR, theta::Float64)
    S = [Int[] for _ in 1:A.n]
    for r in 1:A.n
        m = 0.0; for q in A.ptr[r]:A.ptr[r+1]-1; A.col[q] != r && (m = max(m, -A.val[q])); end
        m > 0 || continue
        for q in A.ptr[r]:A.ptr[r+1]-1; A.col[q] != r && -A.val[q] >= theta*m && push!(S[r], A.col[q]); end
    end
    S
end

"The coarse/fine split: cells in order of how many others lean on them (buckets), then the second pass."
function _rs_split(S)
    n = length(S); T = [Int[] for _ in 1:n]; for r in 1:n, c in S[r]; push!(T[c], r); end
    state = zeros(Int8, n); w = length.(T); top = maximum(w; init=0); B = [Int[] for _ in 0:2top+1]                      # 1 coarse, 2 fine
    for r in n:-1:1; (isempty(S[r]) && isempty(T[r])) ? (state[r] = 2) : push!(B[w[r]+1], r); end
    k = top + 1
    while k >= 1
        if isempty(B[k]); k -= 1; continue; end
        r = pop!(B[k]); (state[r] == 0 && w[r] == k - 1) || continue
        if k == 1; state[r] = isempty(S[r]) ? 1 : 2; continue; end
        state[r] = 1
        for c in T[r]
            state[c] == 0 || continue; state[c] = 2
            for d in S[c]; if state[d] == 0; w[d] += 1; w[d] + 1 > length(B) && push!(B, Int[]); push!(B[w[d]+1], d); k = max(k, w[d] + 1); end; end
        end
        for d in S[r]; if state[d] == 0; w[d] -= 1; push!(B[w[d]+1], d); end; end
    end
    C = state .== 1; mark = zeros(Int, n)
    for r in 1:n                                                                            # second pass
        (C[r] || isempty(S[r])) && continue; for c in S[r]; C[c] && (mark[c] = r); end; extra = 0
        for f in S[r]
            C[f] && continue; any(c -> mark[c] == r, S[f]) && continue
            if extra == 0; extra = f; mark[f] = r; else; C[r] = true; extra = 0; break; end   # two fine neighbours without a common coarse cell: this cell becomes coarse
        end
        extra > 0 && (C[extra] = true)
    end
    BitVector(C)
end

"The standard interpolation to the coarse cells `C` (numbered by `cidx`)."
function _rs_interp(A::HCSR, S, C, cidx, nc::Int)
    n = A.n; pos = zeros(Int, n); strong = zeros(Int, n); ptr = ones(Int, n + 1); col = Int[]; val = Float64[]
    for r in 1:n
        if C[r]; push!(col, cidx[r]); push!(val, 1.0); ptr[r+1] = length(col) + 1; continue; end
        K = Int[]; for c in S[r]; strong[c] = r; C[c] && (push!(K, c); pos[c] = length(K)); end; w = zeros(length(K)); d = 0.0
        for q in A.ptr[r]:A.ptr[r+1]-1
            c = A.col[q]; a = A.val[q]
            if c == r; d += a
            elseif strong[c] == r && C[c]; w[pos[c]] += a
            elseif strong[c] == r                                                           # a strong fine neighbour: shared out over the coarse cells it also touches
                s = 0.0; for e in A.ptr[c]:A.ptr[c+1]-1; m = A.col[e]; (m != c && pos[m] > 0 && A.val[e] < 0) && (s += A.val[e]); end
                if s < 0; for e in A.ptr[c]:A.ptr[c+1]-1; m = A.col[e]; (m != c && pos[m] > 0 && A.val[e] < 0) && (w[pos[m]] += a*A.val[e]/s); end
                else; d += a; end
            else; d += a; end
        end
        for c in K; pos[c] = 0; end
        if !isempty(K) && d > 0
            w .*= -1/d; m = maximum(w); keep = findall(>=(AMG_TRUNC*m), w); length(keep) > AMG_PMAX && (keep = keep[partialsortperm(w[keep], 1:AMG_PMAX; rev=true)]); f = sum(w)/sum(w[keep]); o = sortperm([cidx[K[x]] for x in keep])
            for x in o; push!(col, cidx[K[keep[x]]]); push!(val, f*w[keep[x]]); end
        end
        ptr[r+1] = length(col) + 1
    end
    HCSR(n, nc, ptr, col, val)
end

"The colours of the lines of a level (greedy)."
function _line_sets(A::HCSR, lines)
    col = _greedy_colours(_line_graph(A, lines)[1])
    [findall(==(c), col) for c in 1:maximum(col; init=0)]
end

"At most `K` colours for the cells of `A`: the sets, and per cell the positions of its couplings inside its colour."
function _capped_sets(A::HCSR, K::Int)
    col = zeros(Int, A.n); w = zeros(K)
    for sweep in 1:3, r in 1:A.n                                                            # each cell takes the colour it is least coupled to
        fill!(w, 0.0); for q in A.ptr[r]:A.ptr[r+1]-1; c = A.col[q]; (c != r && col[c] > 0) && (w[col[c]] += abs(A.val[q])); end
        k = argmin(w); (col[r] == 0 || w[k] < w[col[r]]) && (col[r] = k)
    end
    sets = [findall(==(c), col) for c in 1:K]; filter!(!isempty, sets)
    sets, [[q for q in A.ptr[r]:A.ptr[r+1]-1 if A.col[q] != r && col[A.col[q]] == col[r]] for r in 1:A.n]
end

"""
    build_general_mg(A, lines; backend, gather=nothing, maxlev=30) -> MGHierarchy

The hierarchy of `A` smoothed by `lines` on its first level; `gather` (`_facesys_gather_plan`) records the plan of the refresh.
"""
function build_general_mg(A::HCSR, lines::Vector{Vector{Int}}; backend=CPU(), gather=nothing, maxlev::Integer=30)
    plan = gather !== nothing; precs = Any[]; levels = MGLevel[]; Al = A; Ll = lines; minline = Inf; ckind = ""
    for lev in 1:maxlev
        n = Al.n; facs = [_linefac(Al, L) for L in Ll]; pmn = minimum(minimum(f[2]) for f in facs)
        (pmn > 0 && all(f -> all(isfinite, f[2]), facs)) || throw(ArgumentError(@sprintf("build_general_mg: level %d has a non-positive line-factor pivot %.3e (refused)", lev, pmn)))
        minline = min(minline, pmn); P = nothing; sets = Vector{Int}[]; same = nothing
        if lev > 1
            sets, same = _capped_sets(Al, AMG_COLOURS); for r in 1:n, q in same[r]; facs[r][2][1] += 0.5abs(Al.val[q]); end
        end
        if n > AMG_COARSEST && lev < maxlev
            S = _strong(Al, AMG_THETA); C = _rs_split(S); nc = count(C); cidx = cumsum(C)
            nc < 0.9n && (P = _rs_interp(Al, S, C, cidx, nc))
        end
        if P === nothing
            n <= MG_COARSE_INVERSE_MAX || throw(ArgumentError("build_general_mg: the coarsest level has $n cells (refused)"))
            Dn = hdense(Al); isposdef(Symmetric(Dn)) || throw(ArgumentError("build_general_mg: the coarsest operator ($n cells) is not positive definite (refused)"))
            Minv = inv(Dn); ckind = "dense Float64 inverse ($n cells)"
            push!(levels, _mglevel(backend, Al, Ll, facs, Vector{Vector{Int}}(), nothing, :dense, Minv, falses(length(Ll)), 0, (n=n, lines=length(Ll), st=nothing)))
            plan && push!(precs, _plan_lines(Al, Ll, nothing; check=false)); break
        end
        R = htranspose(P); T = hmul(R, Al); Craw = hmul(T, P); Ac = hsym_drop(Craw)
        push!(levels, _mglevel(backend, Al, Ll, facs, lev > 1 ? sets : _line_sets(Al, Ll), P, :none, zeros(0, 0), C, 0, (n=n, lines=length(Ll), st=nothing)))
        plan && push!(precs, _plan_fixedP(Al, Ll, P, R, T, Craw, Ac, same))
        Al = Ac; Ll = [[c] for c in 1:Ac.n]
    end
    h = MGHierarchy(backend, levels, 1, 0, ckind, minline, Inf, nothing, 0, 0, nothing)
    plan && (h.plan = _mg_device_plan(backend, h, precs, gather))
    h
end

"A level's refresh plan with the interpolation kept: line factors, the two products, the symmetrisation."
function _plan_fixedP(A::HCSR, lines, P::HCSR, R::HCSR, T::HCSR, Craw::HCSR, Ac::HCSR, same)
    lf = _plan_lines(A, lines, nothing; check=true); z = Int[]
    same === nothing || (lf = merge(lf, (dptr=vcat(1, 1 .+ cumsum(length.(same))), dsrc=isempty(same) ? Int[] : reduce(vcat, same), l1=true)))   # (lines of one cell: position = cell)
    tptr, tcol, tpp, ta, tb = hmul_plan(R, A); (tptr == T.ptr && tcol == T.col) || error("_plan_fixedP: R A's pattern")
    cptr, ccol, cpp, ca, cb = hmul_plan(T, P); (cptr == Craw.ptr && ccol == Craw.col) || error("_plan_fixedP: (R A) P's pattern")
    sp, scol, si1, si2, drops = hsym_plan(Craw); (sp == Ac.ptr && scol == Ac.col) || error("_plan_fixedP: the symmetrisation's pattern")
    merge(lf, (sline=z, wofs=z, nw=0, gptr=[1], gq=z, ge=z, sptr=[1], psrc=z, rpos=z, ce1=z, cem=z, tpp=tpp, ta=ta, tb=tb, nt=length(T.val), cpp=cpp, ca=ca, cb=cb,
               ncr=length(Craw.val), si1=si1, si2=si2, zskip=0, drops=drops))
end

"The couplings inside a colour, half their size on the smoother's diagonal."
@kernel function _k_rf_l1!(lden, val, dptr, dsrc)
    g = @index(Global)
    @inbounds begin
        s = 0.0; for t in dptr[g]:dptr[g+1]-Int32(1); s += abs(val[dsrc[t]]); end
        lden[g] += 0.5s
    end
end

"The hierarchy the mesh needs: line to line on a mesh of rows and columns, the general one with free cells."
is_hybrid(m::PBMesh) = m.nblk > 2
function build_pressure_mg(sys::FaceSystem, m::PBMesh; backend=CPU(), plan::Bool=false)
    is_hybrid(m) || return build_schaffer_mg(sys, m; backend, plan)
    ptr = _host(m.jl_ptr); cell = _host(m.jl_cell)
    build_general_mg(facesys_hcsr(sys, m), [Int.(cell[ptr[l]:ptr[l+1]-1]) for l in 1:length(ptr)-1]; backend, gather=plan ? _facesys_gather_plan(m) : nothing)
end
