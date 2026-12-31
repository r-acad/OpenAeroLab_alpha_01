# R4: the steady balances of the low-speed solver on ordinary and dual numbers, their exact sparse Jacobian (coloured), Newton steps and the adjoint.
# Expects `const P = PBCav` (the copy of make_copy.jl) and ForwardDiff to be loaded.
using SparseArrays, LinearAlgebra, Printf
import ForwardDiff
const FD = ForwardDiff
const CH = 12                                                     # directions per evaluation
struct R4Tag end
const D12 = FD.Dual{R4Tag,Float64,CH}
FD.:≺(::Type{R4Tag}, ::Type{R4Tag}) = false
val(x::Float64) = x; val(x::FD.Dual) = FD.value(x)
P.pb_maxabs(x::AbstractArray{<:FD.Dual}; backend=nothing) = maximum(abs ∘ val, x; init=0.0)
P.pb_sum(x::AbstractArray{T}; backend=nothing) where {T<:FD.Dual} = sum(x; init=zero(T))

P.sst_terms(x::Vararg{Real}) = P.sst_terms(promote(x...)...)
P.sst_separation_sensor(x::Vararg{Real}) = P.sst_separation_sensor(promote(x...)...)
P.sst_separation_a1(x::Vararg{Real}) = P.sst_separation_a1(promote(x...)...)

# ---- the solver's containers with entries of type T; shared arrays stay shared ----
function retype(::Type{T}, x, seen=IdDict()) where {T}
    haskey(seen, x) && return seen[x]
    y = if x isa Array{Float64}; T.(x)
    elseif x isa P.FaceSystem || x isa P.MGPolicyState || x isa P.LoadsWork || x isa P.PBState || x isa P.BCSet
        typeof(x).name.wrapper((retype(T, getfield(x, f), seen) for f in fieldnames(typeof(x)))...)
    elseif x isa P.TurbWork
        typeof(x).name.wrapper((f in (:tr, :lam, :accel, :w7, :fjk, :fik, :fjw, :fiw) ? getfield(x, f) : retype(T, getfield(x, f), seen) for f in fieldnames(typeof(x)))...)
    elseif x isa P.PBWork
        typeof(x).name.wrapper((f in (:lsq, :kw, :fj, :fi, :mg, :cpl) ? getfield(x, f) : retype(T, getfield(x, f), seen) for f in fieldnames(typeof(x)))...)
    else x end
    ismutable(x) && !(x isa Symbol) && !(x isa String) && (seen[x] = y); y
end

"Everything the balances need: q = (u, v, p, k, omega) per cell, F per face, Fb per boundary face, the circulation."
struct Prob{TM,TB,TC,TF}
    m::TM; bc::TB; cfg::TC; fs::TF; nc::Int; nf::Int; nb::Int; n::Int; walls::Vector{Int}
end
function Prob(m, bc, cfg, fs, lw)
    c = P.with_config(cfg; pseudo_dtmax=1e30, pseudo_ec=1e30, pseudo_ev=1e30, pseudo_dtmin=0.0)
    Prob(m, bc, c, fs, m.nc, m.nf, m.nb, 5m.nc + m.nf + m.nb + 1, Int.(lw.walls))
end
cu(c, s) = 5(c - 1) + s
fu(p, f) = 5p.nc + f
bu(p, b) = 5p.nc + p.nf + b
struct Store{TS,TW,TB,TL}; st::TS; w::TW; bc::TB; lw::TL; end
Store(::Type{T}, p, st, w, lw) where {T} = (s = Store(retype(T, st), retype(T, w), retype(T, p.bc), retype(T, lw)); s.st.dt = 1.0; s)                # dt: read, times zero

function pack(p, st, G)
    q = zeros(p.n)
    for (s, a) in ((1, st.ux), (2, st.uy), (3, st.p), (4, st.rk), (5, st.rw)), c in 1:p.nc; q[cu(c, s)] = a[c, 1, 2]; end
    for f in 1:p.nf; q[fu(p, f)] = st.F[f, 1, 2]; end
    for b in 1:p.nb; q[bu(p, b)] = st.Fb[b, 1, 2]; end
    q[end] = G; q
end
function unpack!(st, p, q)
    for (s, a) in ((1, st.ux), (2, st.uy), (3, st.p), (4, st.rk), (5, st.rw)), c in 1:p.nc; x = q[cu(c, s)]; for L in 1:3; a[c, 1, L] = x; end; end
    for f in 1:p.nf, L in 1:3; st.F[f, 1, L] = q[fu(p, f)]; end
    for b in 1:p.nb, L in 1:3; st.Fb[b, 1, L] = q[bu(p, b)]; end
end
"The far field for the angle `a` (degrees) and circulation g: values, and their derivatives by g (exact: at most quadratic) and by a (radians)."
function farfield(p, a, g; h=1e-4)
    at(a, g) = (b = deepcopy(p.bc); P.set_farfield!(b, p.m, P.FreeStream(; U=p.fs.U, alpha=a, p_inf=p.fs.p_inf, rho=p.fs.rho, chord=p.fs.chord, xref=p.fs.xref, yref=p.fs.yref), g); (b.ub, b.vb, b.pb))
    v = at(a, g); gp = at(a, g + 1); gm = at(a, g - 1); ap = at(a + rad2deg(h), g); am = at(a - rad2deg(h), g)
    (v, map((x, y) -> (x .- y)/2, gp, gm), map((x, y) -> (x .- y)/2h, ap, am))
end
function setbc!(S, vals); copyto!(S.bc.ub, vals[1]); copyto!(S.bc.vb, vals[2]); copyto!(S.bc.pb, vals[3]); end

"The balances at S.st (every level equal) with S.bc: per cell x, y momentum, mass, k, omega; per face F_interpolated - F; per boundary face the same. r's last entry is left."
function balances!(r, S, p)
    m, cfg, st, w = p.m, p.cfg, S.st, S.w; T = w.turb; nf = p.nf
    P.turb_update!(w, m, st, S.bc, cfg) || error("the turbulence terms are not finite")
    P.assemble_momentum!(w, m, st, S.bc, cfg, 0.0)
    u = P.lev(st.ux, 1); v = P.lev(st.uy, 1); F = P.lev(st.F, 1); Fb = P.lev(st.Fb, 1); up = w.msx.upper; lo = w.msx.lower
    copyto!(w.msx.diag, w.a); P.momentum_H!(w, m, st, cfg); copyto!(w.Fprev, F); copyto!(w.Fbprev, Fb); P.rhie_chow_flux!(w, m, st, S.bc, cfg, 1.0)
    for f in 1:nf; r[fu(p, f)] = w.Fs[f] - F[f]; end
    for b in 1:p.nb; r[bu(p, b)] = w.Fbs[b] - Fb[b]; end
    Threads.@threads for c in 1:p.nc
        ax = w.bsx[c] - m.vol[c]*w.ggx[c] - w.as_[c]*u[c]; ay = w.bsy[c] - m.vol[c]*w.ggy[c] - w.as_[c]*v[c]; d = zero(eltype(r))
        for j in 1:4
            e = m.cface[j, c]
            if e > nf; d -= Fb[e-nf]
            elseif e > 0; ax -= up[e]*u[m.nei[e]]; ay -= up[e]*v[m.nei[e]]; d -= F[e]
            else ax -= lo[-e]*u[m.own[-e]]; ay -= lo[-e]*v[m.own[-e]]; d += F[-e]; end
        end
        r[cu(c, 1)] = ax; r[cu(c, 2)] = ay; r[cu(c, 3)] = d
    end
    P.assemble_komega!(w, m, st, S.bc, cfg; time_term=false)
    for (s, A, x) in ((4, T.ksys, T.k), (5, T.wsys, T.w)); cellrow!(r, A, x, p, s); end
    r
end
function cellrow!(r, A, x, p, s)
    m = p.m
    Threads.@threads for c in 1:p.nc
        a = A.rhs[c] - A.diag[c]*x[c]
        for j in 1:4
            e = m.cface[j, c]
            if 0 < e <= p.nf; a -= A.upper[e]*x[m.nei[e]]
            elseif e < 0; a -= A.lower[-e]*x[m.own[-e]]; end
        end
        r[cu(c, s)] = a
    end
end
"The load on each wall face (x and y force on the body), after balances!."
function wallloads!(S, p)
    P.loads_gradients!(S.lw, S.st, p.m, S.bc, S.w, p.cfg)
    lw = S.lw; m = p.m; u = P.lev(S.st.ux, 1); v = P.lev(S.st.uy, 1); be = p.cfg.backend
    P.momentum_bface_terms!(lw.bdg, lw.bfx, lw.bfy, m, S.bc, p.cfg, u, v, lw.fb0, lw.ubf, lw.vbf, lw.gux, lw.guy, lw.gvx, lw.gvy; mub=S.w.mub)
    P._launch!(P._k_wall_loads!, be, lw.nwall, lw.fpx, lw.fpy, lw.fvx, lw.fvy, lw.mp, lw.mv, lw.walls, lw.pbf, u, v, lw.bdg, lw.bfx, lw.bfy, m.bown, m.bSx, m.bSy, m.bxf, m.byf, p.fs.xref, p.fs.yref)
    lw.fpx .+ lw.fvx, lw.fpy .+ lw.fvy
end
qc(p) = 0.5*p.fs.rho*p.fs.U^2*p.fs.chord
coeffs(fx, fy, a, p) = ((-fx*sind(a) + fy*cosd(a))/qc(p), (fx*cosd(a) + fy*sind(a))/qc(p))
"The whole residual on ordinary numbers and (C_L, C_D)."
function residual!(r, S, p, q, a)
    unpack!(S.st, p, q); setbc!(S, farfield(p, a, q[end])[1]); balances!(r, S, p)
    fx, fy = wallloads!(S, p); cl, cd = coeffs(sum(fx), sum(fy), a, p)
    r[end] = q[end] - 0.5*cl*p.fs.U*p.fs.chord
    r, cl, cd
end

# ---- colours: cells within `reach` faces of each other never share one ----
function balls(m, R)
    nb = [Int[] for _ in 1:m.nc]; for f in 1:m.nf; push!(nb[m.own[f]], m.nei[f]); push!(nb[m.nei[f]], m.own[f]); end
    out = Vector{Vector{Int}}(undef, m.nc)
    Threads.@threads for c in 1:m.nc
        s = [c]; seen = Set(s); i0 = 1
        for _ in 1:R; i1 = length(s); for i in i0:i1, n in nb[s[i]]; n in seen || (push!(seen, n); push!(s, n)); end; i0 = i1 + 1; end
        out[c] = s
    end
    out
end
function colours(big)
    col = zeros(Int, length(big))
    for c in eachindex(big)
        used = Set(col[n] for n in big[c]); k = 1; while k in used; k += 1; end; col[c] = k
    end
    col
end
struct Pattern; reach::Vector{Vector{Int}}; col::Vector{Int}; slots::Vector{Vector{Int}}; nslot::Int; ncol::Int; end
"Columns are held by cells: a cell's five unknowns, then the fluxes of the faces it owns and of its boundary faces. A row reads columns of cells within R faces."
function Pattern(p; R=4)
    m = p.m; slots = [[cu(c, s) for s in 1:5] for c in 1:p.nc]
    for f in 1:p.nf; push!(slots[m.own[f]], fu(p, f)); end
    for b in 1:p.nb; push!(slots[m.bown[b]], bu(p, b)); end
    col = colours(balls(m, 2R)); Pattern(balls(m, R), col, slots, maximum(length, slots), maximum(col))
end
rowcell(p, i) = i <= 5p.nc ? (i - 1) ÷ 5 + 1 : i <= 5p.nc + p.nf ? Int(p.m.own[i-5p.nc]) : Int(p.m.bown[i-5p.nc-p.nf])

"The exact Jacobian at q (angle a), the gradients of C_L and C_D by q, and both by the angle (radians) at fixed q."
function jacobian(SD, p, pat, q, a)
    vals, dg, da = farfield(p, a, q[end])
    n = p.n; m = p.m; qd = Vector{D12}(undef, n); r = Vector{D12}(undef, n); nw = length(p.walls)
    I = [Int[] for _ in 1:Threads.maxthreadid()]; J = deepcopy(I); V = [Float64[] for _ in I]; gl = zeros(n); gd = zeros(n)
    dirs = [(k, s) for s in 1:pat.nslot for k in 1:pat.ncol]; r0 = nothing; F0 = (0.0, 0.0)
    byc = [Int[] for _ in 1:pat.ncol]; for c in 1:p.nc; push!(byc[pat.col[c]], c); end
    colpos = [Dict(pat.col[c] => c for c in pat.reach[x]) for x in 1:p.nc]
    for part in Iterators.partition(dirs, CH)
        qd .= q
        for (t, (k, s)) in enumerate(part), c in byc[k]
            s <= length(pat.slots[c]) || continue
            j = pat.slots[c][s]; qd[j] = D12(q[j], FD.Partials(ntuple(i -> i == t ? 1.0 : 0.0, CH)))
        end
        unpack!(SD.st, p, qd); setbc!(SD, vals); balances!(r, SD, p); fx, fy = wallloads!(SD, p)
        r0 === nothing && (r0 = val.(r); F0 = (sum(val, view(fx, 1:nw)), sum(val, view(fy, 1:nw))))
        Threads.@threads :static for i in 1:n-1
            pr = FD.partials(r[i]); id = Threads.threadid(); cp = colpos[rowcell(p, i)]
            for (t, (k, s)) in enumerate(part)
                d = pr[t]; d == 0 && continue
                c = get(cp, k, 0); (c > 0 && s <= length(pat.slots[c])) || error("row $i reads a column outside its reach")
                push!(I[id], i); push!(J[id], pat.slots[c][s]); push!(V[id], d)
            end
        end
        for x in 1:nw
            cp = colpos[Int(m.bown[p.walls[x]])]; px = FD.partials(fx[x]); py = FD.partials(fy[x])
            for (t, (k, s)) in enumerate(part)
                px[t] == 0 && py[t] == 0 && continue
                c = get(cp, k, 0); (c > 0 && s <= length(pat.slots[c])) || error("wall face $x reads a column outside its reach")
                l, d = coeffs(px[t], py[t], a, p); gl[pat.slots[c][s]] += l; gd[pat.slots[c][s]] += d
            end
        end
    end
    # the circulation and the angle act through the far field only
    two(v, x, y) = D12.(v, [FD.Partials(ntuple(i -> i == 1 ? x[b] : i == 2 ? y[b] : 0.0, CH)) for b in eachindex(v)])
    qd .= q; unpack!(SD.st, p, qd); setbc!(SD, (two(vals[1], dg[1], da[1]), two(vals[2], dg[2], da[2]), two(vals[3], dg[3], da[3]))); balances!(r, SD, p); fx, fy = wallloads!(SD, p)
    col(t) = [i < n ? FD.partials(r[i])[t] : 0.0 for i in 1:n]
    cg = col(1); ra = col(2)
    lg, dgg = coeffs(sum(x -> FD.partials(x)[1], view(fx, 1:nw)), sum(x -> FD.partials(x)[1], view(fy, 1:nw)), a, p)
    la, daa = coeffs(sum(x -> FD.partials(x)[2], view(fx, 1:nw)), sum(x -> FD.partials(x)[2], view(fy, 1:nw)), a, p)
    cl, cd = coeffs(F0..., a, p); la -= cd; daa += cl                               # the lift axis turns with the angle
    gl[end] = lg; gd[end] = dgg
    h = 0.5*p.fs.U*p.fs.chord
    i1 = reduce(vcat, I); j1 = reduce(vcat, J); v1 = reduce(vcat, V)
    k = findall(!=(0), cg); append!(i1, k); append!(j1, fill(n, length(k))); append!(v1, cg[k])
    k = findall(!=(0), gl); append!(i1, fill(n, length(k))); append!(j1, k); append!(v1, -h*gl[k]); push!(i1, n); push!(j1, n); push!(v1, 1.0)
    ra[end] = -h*la; r0[end] = q[end] - h*cl
    (A=sparse(i1, j1, v1, n, n), r=r0, ra=ra, gl=gl, gd=gd, la=la, da=daa, cl=cl, cd=cd)
end
"A random direction pushed through the balances at once (checks the colouring)."
function directional(SD, p, q, a, x)
    vals, dg, _ = farfield(p, a, q[end]); one1(v, d) = D12(v, FD.Partials(ntuple(i -> i == 1 ? d : 0.0, CH)))
    r = Vector{D12}(undef, p.n); unpack!(SD.st, p, one1.(q, x)); setbc!(SD, map((v, d) -> one1.(v, d*x[end]), vals, dg)); balances!(r, SD, p); fx, fy = wallloads!(SD, p); nw = length(p.walls)
    l, _ = coeffs(sum(y -> FD.partials(y)[1], view(fx, 1:nw)), sum(y -> FD.partials(y)[1], view(fy, 1:nw)), a, p)
    out = [FD.partials(r[i])[1] for i in 1:p.n-1]; push!(out, x[end] - 0.5*p.fs.U*p.fs.chord*l); out
end
"Row and column scales: rows to unit largest entry, columns by the unknown's own size."
# ---- the linear solver. Two lessons of the hydrofoil solver (cav_lin.jl, lustrategy and luordering; 24 Nov): UMFPACK's own choice took its unsymmetric strategy, many times the work; the
# symmetric one with nested dissection wants a full diagonal. So the mass rows get the flux rows of their faces added (then they hold the pressure's own coefficient), and the circulation, whose
# row and column are dense, is taken out and put back by a border.
struct Lin; lu; T; d; c; b; r; ann; w; wt; scale; end
function massrows(p)
    m = p.m; I = collect(1:p.n); J = collect(1:p.n); V = ones(p.n); add(c, j, v) = (push!(I, cu(c, 3)); push!(J, j); push!(V, v))
    for f in 1:p.nf; add(m.own[f], fu(p, f), -1.0); add(m.nei[f], fu(p, f), 1.0); end; for b in 1:p.nb; add(m.bown[b], bu(p, b), -1.0); end
    sparse(I, J, V, p.n, p.n)
end
function solver(A, q, p; strategy=3, ordering=3)
    c = ones(p.n); for i in 1:p.nc; c[cu(i, 4)] = max(q[cu(i, 4)], 1e-12); c[cu(i, 5)] = max(q[cu(i, 5)], 1e-12); end
    T = massrows(p); B = T*A*Diagonal(c); rowmax(M) = (s = zeros(size(M, 1)); for (i, v) in zip(rowvals(M), nonzeros(M)); s[i] = max(s[i], abs(v)); end; s); d = 1 ./ rowmax(B); B = Diagonal(d)*B
    k = 1:p.n-1; ctl = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); ctl[6] = strategy; ordering > 0 && (ctl[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = ordering)
    b = Vector(B[k, p.n]); r = Vector(B[p.n, k]); nt = BLAS.get_num_threads(); BLAS.set_num_threads(min(4, Threads.nthreads())); F = lu(B[k, k]; control=ctl); BLAS.set_num_threads(nt)
    Lin(F, T, d, c, b, r, B[p.n, p.n], F \ b, transpose(F) \ r, 1 ./ rowmax(A*Diagonal(c)))
end
function solve(L, g)
    h = L.d .* (L.T*g); k = 1:length(h)-1; z = L.lu \ h[k]; x = (h[end] - dot(L.r, z))/(L.ann - dot(L.r, L.w)); L.c .* vcat(z .- x .* L.w, x)
end
function tsolve(L, g)
    h = L.c .* g; k = 1:length(h)-1; z = transpose(L.lu) \ h[k]; x = (h[end] - dot(L.b, z))/(L.ann - dot(L.b, L.wt)); transpose(L.T)*(L.d .* vcat(z .- x .* L.wt, x))
end
scaled(L, r) = maximum(abs, L.scale .* r)
"Backward errors of A x = g and A' y = g for a random g: the residual of a row over the sum of the sizes of its terms, the largest of all rows."
function solvecheck(A, L)
    g = randn(size(A, 1)); B = abs.(A); x = solve(L, g); y = tsolve(L, g)
    maximum(abs.(A*x .- g) ./ (B*abs.(x) .+ abs.(g))), maximum(abs.(transpose(A)*y .- g) ./ (transpose(B)*abs.(y) .+ abs.(g)))
end
