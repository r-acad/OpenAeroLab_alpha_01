# =====================================================================================================================
# sensitivity.jl -- exact sensitivities of a settled free-air flow (30 Dec 2026).
#
# How lift, drag and pitching moment change with the angle of attack, with the transition stations and with the shape of
# the section, from ONE flow: the derivative of the discrete equations themselves and one transposed solve per quantity
# (the discrete adjoint), as in the density-based solvers of this project. No second flow. The angle and the stations have no
# step to choose; a change of the section goes through two meshes a small step apart (shape_derivative), with one flow.
#
# NOT included by PBCav.jl: `include("PBCav.jl"); include("sensitivity.jl")`. It needs ForwardDiff and runs on the processor.
#
# THE EQUATIONS ARE THE SOLVER'S. The solver's own kernels run on dual numbers (the containers' type bounds were widened
# from Float64 to Real for it, no arithmetic was touched), so the derivative belongs to the equations that were solved, not
# to a copy of them. A settled flow satisfies, without any pseudo-time term:
#   per cell           momentum in x and y (assemble_momentum!), mass (the sum of the face fluxes), k and omega
#   per face           the momentum-interpolated flux (rhie_chow_flux!) minus the flux: the fluxes are unknowns of their own
#   per boundary face  the same
#   once               the circulation of the far field's vortex minus U c C_L/2
# Unknowns: (u, v, p, rho k, rho omega) per cell, F per face, Fb per boundary face, the circulation.
#
# THE MATRIX. Cells within 4 faces of each other are read by one row; cells more than 8 apart share a colour, about 60 of
# them. 12 directions go through the kernels at once. LU by UMFPACK with its symmetric strategy and nested dissection: the
# mass rows get the flux rows of their faces added, which gives them the pressure's own coefficient on the diagonal, and
# the circulation, whose row and column are dense, is a border. 74,000 cells: about 1.2e9 entries, 18 GB, 2 to 5 minutes. The
# factors are made once: the later matrices of the same flow differ little, and GMRES with the first factors solves them.
#
# LIMITS. SST model, free air, one processor. The derivative is the one on the side of every switch (upwind side, limiter)
# where the flow lies. A transition station that follows the flow is HELD at its place: the derivatives by the two stations are
# given beside the others. Where a march held the cells of the separation correction (steady.misfits not zero), the flow decides
# them anew here: `moved` says by how much the loads changed.
# =====================================================================================================================
module PBCavSensitivity
using ..PBCav, SparseArrays, LinearAlgebra, Printf
import ForwardDiff
const P = PBCav
const FD = ForwardDiff
const WIDTH = 12                                                  # directions per evaluation
struct Tag end
const Dual = FD.Dual{Tag,Float64,WIDTH}
FD.:≺(::Type{Tag}, ::Type{Tag}) = false
export SteadyCase, flow_vector, balances, linearise, settle, sensitivities, shape_derivative

val(x::Float64) = x
val(x::Dual) = FD.value(x)
part(x::Dual, i) = FD.partials(x)[i]
dual(v, d) = Dual(v, FD.Partials(ntuple(i -> i <= length(d) ? Float64(d[i]) : 0.0, WIDTH)))
P.pb_maxabs(x::AbstractArray{Dual}; backend=nothing) = maximum(abs ∘ val, x; init=0.0)
P.pb_sum(x::AbstractArray{Dual}; backend=nothing) = sum(x; init=zero(Dual))
# the point functions take arguments of one type; cell geometry stays Float64
P.sst_terms(x::Vararg{Real}) = P.sst_terms(promote(x...)...)
P.sst_separation_sensor(x::Vararg{Real}) = P.sst_separation_sensor(promote(x...)...)
P.sst_separation_a1(x::Vararg{Real}) = P.sst_separation_a1(promote(x...)...)

# ---- the case, and the solver's containers with entries of another type ----------------------------------------------
"""
    SteadyCase(m, bc, cfg, fs, w; vortex)

The settled flow's surroundings: mesh, conditions, settings without the pseudo-time terms, free stream, work arrays. `w` must
come from `pbwork(m, bc, cfg)`, its transition stations set. `vortex`: whether the march carried the far field's vortex
(PB_VORTEX=point, as in the app); it has to be said, because the two are different flows.
"""
struct SteadyCase{TM,TB,TC,TF,TW,TL}
    m::TM; bc::TB; cfg::TC; fs::TF; w::TW; lw::TL
    nc::Int; nf::Int; nb::Int; n::Int; walls::Vector{Int}; vortex::Bool
end
function SteadyCase(m, bc, cfg, fs, w; vortex::Bool)
    cfg.turbulence === :sst || throw(ArgumentError("sensitivities: the SST model only (this flow has $(cfg.turbulence))"))
    m.vol isa Vector || throw(ArgumentError("sensitivities: the mesh and the flow must be on the processor (to_host)"))
    cfg.domain === :freeair && fs.rho == cfg.rho_l || throw(ArgumentError("sensitivities: a section in free air only (freeair_config), with one density"))
    c = P.with_config(cfg; pseudo_dtmax=1e30, pseudo_ec=1e30, pseudo_ev=1e30, pseudo_dtmin=0.0); lw = P.LoadsWork(m)
    SteadyCase(m, bc, c, fs, w, lw, m.nc, m.nf, m.nb, 5m.nc + m.nf + m.nb + 1, Int.(lw.walls), vortex)
end
lever(C) = C.vortex ? 0.5*C.fs.U*C.fs.chord : 0.0                 # the circulation for each unit of lift coefficient; 0 without a vortex
cell(c, s) = 5(c - 1) + s
face(C, f) = 5C.nc + f
bface(C, b) = 5C.nc + C.nf + b
rowcell(C, i) = i <= 5C.nc ? (i - 1) ÷ 5 + 1 : i <= 5C.nc + C.nf ? Int(C.m.own[i-5C.nc]) : Int(C.m.bown[i-5C.nc-C.nf])

"A container of the solver with its Float64 arrays carried to T; arrays that two containers share stay shared, linear-solver parts are left out."
function retype(::Type{T}, x, seen) where {T}
    haskey(seen, x) && return seen[x]
    rebuild(keep) = typeof(x).name.wrapper((f in keep ? getfield(x, f) : retype(T, getfield(x, f), seen) for f in fieldnames(typeof(x)))...)
    y = if x isa Array{Float64}; T.(x)
    elseif x isa P.FaceSystem || x isa P.MGPolicyState || x isa P.LoadsWork || x isa P.PBState || x isa P.BCSet || x isa P.LSQGeom; rebuild(())
    elseif x isa P.TurbWork; rebuild((:tr, :accel, :w7, :fjk, :fik, :fjw, :fiw))
    elseif x isa P.PBWork; rebuild((:kw, :fj, :fi, :mg, :cpl))
    else return x end
    ismutable(x) && (seen[x] = y); y
end
struct Store{TS,TW,TB,TL}; st::TS; w::TW; bc::TB; lw::TL; end
function Store(::Type{T}, C::SteadyCase) where {T}
    seen = IdDict(); st = P.allocate_state(C.m); P.init_state!(st, C.m, (x, y) -> (1.0, 0.0, 0.0)); P.init_turbulence!(st, C.m, C.bc, C.cfg; work=C.w)
    s = Store(retype(T, st, seen), retype(T, C.w, seen), retype(T, C.bc, seen), retype(T, C.lw, seen))
    s.st.dt = 1.0; s                                              # read by the kernels, times zero
end

# ---- the balances ----------------------------------------------------------------------------------------------------
const CELL_FIELDS = (:ux, :uy, :p, :rk, :rw)
"The unknowns of the state `st` with circulation G (0 without a vortex) as one vector."
function flow_vector(C::SteadyCase, st, G)
    C.vortex || G == 0 || throw(ArgumentError("sensitivities: a circulation of $G in a case without a vortex"))
    q = zeros(C.n)
    for (s, f) in enumerate(CELL_FIELDS); a = getfield(st, f); for c in 1:C.nc; q[cell(c, s)] = a[c, 1, 2]; end; end
    for f in 1:C.nf; q[face(C, f)] = st.F[f, 1, 2]; end
    for b in 1:C.nb; q[bface(C, b)] = st.Fb[b, 1, 2]; end
    q[end] = G; q
end
"The state of a vector, every time level the same."
function unpack!(st, C, q)
    for (s, f) in enumerate(CELL_FIELDS); a = getfield(st, f); for L in 1:3, c in 1:C.nc; a[c, 1, L] = q[cell(c, s)]; end; end
    for L in 1:3, f in 1:C.nf; st.F[f, 1, L] = q[face(C, f)]; end
    for L in 1:3, b in 1:C.nb; st.Fb[b, 1, L] = q[bface(C, b)]; end
end
"The far field at the angle `a` (degrees) and circulation g: its values and their derivatives by g and by the angle (per degree)."
function farfield(C, a, g; h=0.01)
    function at(a, g)
        b = deepcopy(C.bc); fs = C.fs
        P.set_farfield!(b, C.m, P.FreeStream(; U=fs.U, alpha=a, p_inf=fs.p_inf, rho=fs.rho, chord=fs.chord, xref=fs.xref, yref=fs.yref), g); (b.ub, b.vb, b.pb)
    end
    half(x, y, h) = map((x, y) -> (x .- y)./2h, x, y)             # at most quadratic in g: exact; in the angle to h^2/6 in radians, 5e-9
    at(a, g), half(at(a, g + 1), at(a, g - 1), 1.0), half(at(a + h, g), at(a - h, g), h)
end
set_far!(S, v) = (copyto!(S.bc.ub, v[1]); copyto!(S.bc.vb, v[2]); copyto!(S.bc.pb, v[3]))

"The balances of S.st under S.bc into r; the last one, the circulation's, is left to the caller."
function balances!(r, S, C)
    m, cfg, st, w = C.m, C.cfg, S.st, S.w; T = w.turb; nf = C.nf
    P.turb_update!(w, m, st, S.bc, cfg) || error("sensitivities: the turbulence terms are not finite")
    P.assemble_momentum!(w, m, st, S.bc, cfg, 0.0)
    u = P.lev(st.ux, 1); v = P.lev(st.uy, 1); F = P.lev(st.F, 1); Fb = P.lev(st.Fb, 1); up = w.msx.upper; lo = w.msx.lower
    copyto!(w.msx.diag, w.a); P.momentum_H!(w, m, st, cfg); copyto!(w.Fprev, F); copyto!(w.Fbprev, Fb); P.rhie_chow_flux!(w, m, st, S.bc, cfg, 1.0)
    for f in 1:nf; r[face(C, f)] = w.Fs[f] - F[f]; end
    for b in 1:C.nb; r[bface(C, b)] = w.Fbs[b] - Fb[b]; end
    Threads.@threads for c in 1:C.nc
        ax = w.bsx[c] - m.vol[c]*w.ggx[c] - w.as_[c]*u[c]; ay = w.bsy[c] - m.vol[c]*w.ggy[c] - w.as_[c]*v[c]; d = zero(eltype(r))
        for j in 1:4
            e = m.cface[j, c]
            if e > nf; d -= Fb[e-nf]
            elseif e > 0; ax -= up[e]*u[m.nei[e]]; ay -= up[e]*v[m.nei[e]]; d -= F[e]
            else ax -= lo[-e]*u[m.own[-e]]; ay -= lo[-e]*v[m.own[-e]]; d += F[-e]; end
        end
        r[cell(c, 1)] = ax; r[cell(c, 2)] = ay; r[cell(c, 3)] = d
    end
    P.assemble_komega!(w, m, st, S.bc, cfg; time_term=false)
    turbrows!(r, T.ksys, T.k, C, 4); turbrows!(r, T.wsys, T.w, C, 5); r
end
function turbrows!(r, A, x, C, s)
    m = C.m
    Threads.@threads for c in 1:C.nc
        a = A.rhs[c] - A.diag[c]*x[c]
        for j in 1:4
            e = m.cface[j, c]
            if 0 < e <= C.nf; a -= A.upper[e]*x[m.nei[e]]
            elseif e < 0; a -= A.lower[-e]*x[m.own[-e]]; end
        end
        r[cell(c, s)] = a
    end
end
"What each wall face adds to (force along x, along y, moment), after balances!."
function wall_loads!(S, C)
    P.loads_gradients!(S.lw, S.st, C.m, S.bc, S.w, C.cfg)
    lw = S.lw; m = C.m; u = P.lev(S.st.ux, 1); v = P.lev(S.st.uy, 1); nw = lw.nwall
    P.momentum_bface_terms!(lw.bdg, lw.bfx, lw.bfy, m, S.bc, C.cfg, u, v, lw.fb0, lw.ubf, lw.vbf, lw.gux, lw.guy, lw.gvx, lw.gvy; mub=S.w.mub)
    P._launch!(P._k_wall_loads!, C.cfg.backend, nw, lw.fpx, lw.fpy, lw.fvx, lw.fvy, lw.mp, lw.mv, lw.walls, lw.pbf, u, v, lw.bdg, lw.bfx, lw.bfy, m.bown, m.bSx, m.bSy, m.bxf, m.byf, C.fs.xref, C.fs.yref)
    k = 1:nw; (lw.fpx[k] .+ lw.fvx[k], lw.fpy[k] .+ lw.fvy[k], lw.mp[k] .+ lw.mv[k])
end
"(C_L, C_D, C_M) of a force and a moment, the axes at the angle a."
coeffs(C, fx, fy, mz, a) = (qc = 0.5*C.fs.rho*C.fs.U^2*C.fs.chord; ((-fx*sind(a) + fy*cosd(a))/qc, (fx*cosd(a) + fy*sind(a))/qc, -mz/(qc*C.fs.chord)))

"""
    balances(C, S, q, a) -> (r, (C_L, C_D, C_M))

Every balance of the flow `q` at the angle `a`, on ordinary numbers (S = Store(Float64, C)). Zero for a settled flow.
"""
function balances(C, S, q, a=C.fs.alpha)
    r = zeros(C.n); unpack!(S.st, C, q); set_far!(S, farfield(C, a, q[end])[1]); balances!(r, S, C); l = coeffs(C, map(sum, wall_loads!(S, C))..., a)
    r[end] = q[end] - lever(C)*l[1]; r, l
end

# ---- the exact matrix ------------------------------------------------------------------------------------------------
"The cells within R faces of each cell, itself first."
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
"Which columns go through the kernels together. A column belongs to a cell: its five unknowns, the fluxes of the faces it owns, those of its boundary faces."
struct Pattern; reach::Vector{Vector{Int}}; colour::Vector{Int}; slots::Vector{Vector{Int}}; nslot::Int; ncolour::Int; end
function Pattern(C::SteadyCase; R=4)
    m = C.m; slots = [[cell(c, s) for s in 1:5] for c in 1:C.nc]; colour = zeros(Int, C.nc)
    for f in 1:C.nf; push!(slots[m.own[f]], face(C, f)); end
    for b in 1:C.nb; push!(slots[m.bown[b]], bface(C, b)); end
    for (c, near) in enumerate(balls(m, 2R)); used = Set(colour[n] for n in near); k = 1; while k in used; k += 1; end; colour[c] = k; end
    Pattern(balls(m, R), colour, slots, maximum(length, slots), maximum(colour))
end
"The derivative of the turbulent share of the cells by the upper and the lower station (per chord length along x), inside the column that holds the station, or the next one away from the nose where it stands on an edge; nothing without stations."
function station_shares(C)
    tr = C.w.turb.tr; tr === nothing && return nothing
    map((:up, :lo)) do f
        g = getfield(tr, f); d = zeros(C.nc); s = g.s; h = 1e-6*(tr.S[end] - tr.S[1]); x(s) = P._interp1(tr.S, tr.x, s)
        k = clamp(f === :up ? searchsortedlast(tr.S, s) : searchsortedfirst(tr.S, s) - 1, 1, length(tr.S) - 1); a, b = max(tr.S[k], s - h), min(tr.S[k+1], s + h)
        g.s = b; vb = P.laminar_field(tr, C.nc); g.s = a; va = P.laminar_field(tr, C.nc); g.s = s; d .= (vb .- va)./(x(b) - x(a)); d
    end
end

"""
    linearise(C, S, pat, q, a) -> (A, r, loads, dq, by_angle, by_station)

The exact Jacobian A of the balances at `q` (S = Store(Dual, C)), the balances r, the loads (C_L, C_D, C_M), their gradients
dq (n x 3) at a fixed angle, and per outer parameter the pair (derivative of the balances, derivatives of the loads) at a
fixed flow: by the angle (per degree) and, with stations, by the upper and the lower one (per chord).
"""
function linearise(C, S, pat, q, a=C.fs.alpha)
    vals, dg, da = farfield(C, a, q[end]); n = C.n; m = C.m; qd = Vector{Dual}(undef, n); r = Vector{Dual}(undef, n); r0 = Float64[]; F0 = (0.0, 0.0, 0.0); dq = zeros(n, 3)
    nt = Threads.maxthreadid(); I = [Int[] for _ in 1:nt]; J = [Int[] for _ in 1:nt]; V = [Float64[] for _ in 1:nt]
    members = [Int[] for _ in 1:pat.ncolour]; for c in 1:C.nc; push!(members[pat.colour[c]], c); end
    bycolour = [Dict(pat.colour[c] => c for c in near) for near in pat.reach]
    column(near, k, s) = (c = get(near, k, 0); (c > 0 && s <= length(pat.slots[c])) || error("sensitivities: a balance reads further than $(length(pat.reach)) cells' reach"); pat.slots[c][s])
    for dirs in Iterators.partition([(k, s) for s in 1:pat.nslot for k in 1:pat.ncolour], WIDTH)
        qd .= q
        for (t, (k, s)) in enumerate(dirs), c in members[k]
            s <= length(pat.slots[c]) && (j = pat.slots[c][s]; qd[j] = Dual(q[j], FD.Partials(ntuple(i -> i == t ? 1.0 : 0.0, WIDTH))))
        end
        unpack!(S.st, C, qd); set_far!(S, vals); balances!(r, S, C); L = wall_loads!(S, C)
        isempty(r0) && (r0 = val.(r); F0 = map(x -> sum(val, x), L))
        Threads.@threads :static for i in 1:n-1
            g = FD.partials(r[i]); id = Threads.threadid(); near = bycolour[rowcell(C, i)]
            for (t, (k, s)) in enumerate(dirs); g[t] == 0 || (push!(I[id], i); push!(J[id], column(near, k, s)); push!(V[id], g[t])); end
        end
        for (x, w) in enumerate(C.walls)
            near = bycolour[Int(m.bown[w])]
            for (t, (k, s)) in enumerate(dirs)
                f = map(y -> part(y[x], t), L); all(iszero, f) && continue
                dq[column(near, k, s), :] .+= coeffs(C, f..., a)
            end
        end
    end
    # what acts through the far field (circulation, angle) and through the stations
    sh = station_shares(C); T = S.w.turb; lam = T.lam === nothing ? nothing : copy(T.lam)
    sh === nothing || (T.lam .= [dual(val(lam[c]), (0.0, 0.0, sh[1][c], sh[2][c])) for c in 1:C.nc])
    qd .= q; unpack!(S.st, C, qd); set_far!(S, map((v, g, a) -> [dual(v[b], (g[b], a[b])) for b in eachindex(v)], vals, dg, da)); balances!(r, S, C); L = wall_loads!(S, C)
    lam === nothing || (T.lam .= lam)
    by(t) = ([i < n ? part(r[i], t) : 0.0 for i in 1:n], collect(coeffs(C, map(x -> sum(y -> part(y, t), x), L)..., a)))
    loads = coeffs(C, F0..., a); h = lever(C); rg, lg = by(1); dq[end, :] .= lg; angle = by(2)
    angle[2] .+= deg2rad(1).*(-loads[2], loads[1], 0.0)                        # the axes of lift and drag turn with the angle
    outer = sh === nothing ? [angle] : [angle, by(3), by(4)]; for (ro, lo) in outer; ro[end] = -h*lo[1]; end
    i1 = reduce(vcat, I); j1 = reduce(vcat, J); v1 = reduce(vcat, V)
    k = findall(!=(0), rg); append!(i1, k); append!(j1, fill(n, length(k))); append!(v1, rg[k])
    k = findall(!=(0), dq[:, 1]); append!(i1, fill(n, length(k))); append!(j1, k); append!(v1, -h.*dq[k, 1]); push!(i1, n); push!(j1, n); push!(v1, 1.0)
    r0[end] = q[end] - h*loads[1]
    (A=sparse(i1, j1, v1, n, n), r=r0, loads=loads, dq=dq, by_angle=outer[1], by_station=outer[2:end])
end

# ---- its factors -----------------------------------------------------------------------------------------------------
struct Factors; lu; T; d; c; b; r; e; w; wt; end
"The mass row of every cell plus the flux rows of its faces: the pressure's own coefficient then stands on the diagonal."
function mass_rows(C)
    m = C.m; I = collect(1:C.n); J = collect(1:C.n); V = ones(C.n); add(c, j, v) = (push!(I, cell(c, 3)); push!(J, j); push!(V, v))
    for f in 1:C.nf; add(m.own[f], face(C, f), -1.0); add(m.nei[f], face(C, f), 1.0); end; for b in 1:C.nb; add(m.bown[b], bface(C, b), -1.0); end
    sparse(I, J, V, C.n, C.n)
end
rowmax(A) = (s = zeros(size(A, 1)); for (i, v) in zip(rowvals(A), nonzeros(A)); s[i] = max(s[i], abs(v)); end; s)
"The size of every unknown: k and omega by their own, the others 1."
sizes(C, q) = (c = ones(C.n); for i in 1:C.nc, s in 4:5; c[cell(i, s)] = max(q[cell(i, s)], 1e-12); end; c)
function Factors(C, A, q)
    c = sizes(C, q); T = mass_rows(C); B = T*A*Diagonal(c); d = 1 ./ rowmax(B); B = Diagonal(d)*B; n = C.n; k = 1:n-1
    set = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); set[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = 3; set[6] = 3     # METIS; the symmetric strategy
    threads = BLAS.get_num_threads(); BLAS.set_num_threads(min(4, Threads.nthreads())); F = lu(B[k, k]; control=set); BLAS.set_num_threads(threads)
    b = Vector(B[k, n]); r = Vector(B[n, k]); Factors(F, T, d, c, b, r, B[n, n], F \ b, transpose(F) \ r)
end
function solve(L::Factors, g)
    h = L.d .* (L.T*g); z = L.lu \ h[1:end-1]; x = (h[end] - dot(L.r, z))/(L.e - dot(L.r, L.w)); L.c .* vcat(z .- x .* L.w, x)
end
function solve_transposed(L::Factors, g)
    h = L.c .* g; z = transpose(L.lu) \ h[1:end-1]; x = (h[end] - dot(L.b, z))/(L.e - dot(L.b, L.wt)); transpose(L.T)*(L.d .* vcat(z .- x .* L.wt, x))
end
"""
    krylov(apply, near, g, s; tol, most=30) -> (x, left)

x with apply(x) = g by GMRES, `near` the solve with the factors of a matrix close to it; the equations are weighed by s. left: what remains, relative to g.
"""
function krylov(apply, near, g, s; tol, most=30)
    r = s .* g; b = norm(r); b == 0 && return zero(g), 0.0
    V = [r ./ b]; Z = Vector{Float64}[]; H = zeros(most + 1, most)
    for k in 1:most
        push!(Z, near(V[k] ./ s)); w = s .* apply(Z[k])
        for _ in 1:2, i in 1:k; h = dot(V[i], w); H[i, k] += h; w .-= h .* V[i]; end
        H[k+1, k] = norm(w); M = H[1:k+1, 1:k]; e = [b; zeros(k)]; y = M \ e
        if norm(M*y - e) <= tol*b || k == most || H[k+1, k] <= eps()*b
            x = reduce(.+, y .* Z); return x, norm(s .* (apply(x) .- g))/b
        end
        push!(V, w ./ H[k+1, k])
    end
end
"The factors at hand, and how many were made."
mutable struct Kept; L; count::Int; end
"x with A x = g, or with its transpose: by the factors at hand, and by A's own where GMRES gets no further than `ok` with those."
function solve!(K::Kept, C, A, q, g, s; transposed=false, tol, ok)
    while true
        own = K.L === nothing; own && (K.L = Factors(C, A, q); K.count += 1); L = K.L
        x, left = transposed ? krylov(y -> transpose(A)*y, y -> solve_transposed(L, y), g, s; tol) : krylov(y -> A*y, y -> solve(L, y), g, s; tol)
        (left <= ok || own) && return x, left
        L = K.L = nothing; GC.gc()                                              # two sets of factors would not fit
    end
end

# ---- Newton steps and the sensitivities ------------------------------------------------------------------------------
"""
    settle(C, S, pat, q, a; steps=8, goal=1e-11) -> (q, E, K, record, moved)

Newton steps with the exact matrix from the march's flow `q`: the flow itself, the last linearisation and the factors at hand.
`record` holds the largest balance (each over the largest term of its row) before every step, `moved` the change of the loads.
A march's settled flow needs one step to five. An error if the balances are not below `goal` after `steps` steps.
"""
function settle(C, S, pat, q, a=C.fs.alpha; steps=8, goal=1e-11, log=nothing)
    q = copy(q); record = Float64[]; K = Kept(nothing, 0); start = nothing
    fail(why) = error("sensitivities: $why; the largest balance before each step: ", join((@sprintf("%.1e", x) for x in record), ", "), ". The flow must come from a march that has settled.")
    while true
        E = linearise(C, S, pat, q, a); s = 1 ./ rowmax(E.A*Diagonal(sizes(C, q))); push!(record, maximum(abs, s .* E.r)); start === nothing && (start = E.loads)
        log === nothing || (@printf(log, "PB SENSITIVITY: Newton %d, largest balance %.2e, CL %.8f CD %.8f CM %.8f\n", length(record) - 1, record[end], E.loads...); flush(log))
        isfinite(record[end]) && all(isfinite, E.loads) || fail("the balances are not finite")
        record[end] <= goal && return (q=q, E=E, K=K, record=record, moved=E.loads .- start)
        length(record) > steps && fail("the flow does not settle in $steps steps")
        d, _ = solve!(K, C, E.A, q, -E.r, s; tol=1e-8, ok=1e-6); for i in 1:C.nc, s in 4:5; j = cell(i, s); d[j] = max(d[j], -0.9q[j]); end                    # k and omega stay positive, cell by cell
        q .+= d
    end
end

"""
    sensitivities(C, q, a; kw...) -> NamedTuple

From the march's flow `q`: loads = (C_L, C_D, C_M) with the balances closed, and `moved`, by how much that changed them;
by_angle, their derivatives per degree WITH THE TRANSITION STATIONS HELD; by_station, those by the upper and the lower station
per chord (empty without stations); stations, where they are held; adjoint (n x 3), for `shape_derivative`; record, the balances
before each Newton step. An error if the flow does not settle.
"""
function sensitivities(C::SteadyCase, q, a=C.fs.alpha; kw...)
    N = settle(C, Store(Dual, C), Pattern(C), q, a; kw...); Y = zeros(C.n, 3)
    for i in 1:3
        y, left = solve!(N.K, C, N.E.A, N.q, N.E.dq[:, i], sizes(C, N.q); transposed=true, tol=1e-12, ok=1e-10)
        left <= 1e-8 || error(@sprintf("sensitivities: the adjoint equations are solved to %.1e only", left)); Y[:, i] .= y
    end
    total((r, l)) = Tuple(l[i] - dot(view(Y, :, i), r) for i in 1:3)
    (loads=N.E.loads, by_angle=total(N.E.by_angle), by_station=map(total, N.E.by_station), adjoint=Y, q=N.q, record=N.record, moved=N.moved, stations=stations(C), vortex=C.vortex, factorisations=N.K.count)
end
"Where the transition stations stand, upper and lower, chords behind the nose; () without them."
stations(C) = C.w.turb.tr === nothing ? () : P.transition_stations(C.w.turb.tr)
"f(C) with the stations of C at x, then C as it was."
function at_stations(f, C, x)
    T = C.w.turb; tr = T.tr; (tr === nothing) == isempty(x) || throw(ArgumentError("shape_derivative: transition stations in one of the cases only")); tr === nothing && return f(C)
    was = (tr.up.s, tr.lo.s); put!(s) = ((tr.up.s, tr.lo.s) = s; P.set_laminar!(T, C.m, P.CPU()))
    put!((P.station_of(tr, x[1], 1), P.station_of(tr, x[2], -1))); try; return f(C); finally; put!(was); end
end

"""
    shape_derivative(R, plus, minus, h, a) -> (dC_L, dC_D, dC_M)

The derivatives by a change of the section, from the result R of `sensitivities` and the two cases with the section changed
by +h and -h (meshes of the same size, made by the same settings). No flow is solved: the balances of the SAME flow on the two meshes give what
the mesh does, the adjoint what the flow answers. The two cases get the stations of R for it. Take h near 1e-7 chords: at 1e-5
the grid lines at the wall cross enough switches of the scheme to spoil a small derivative by 1e-3 to 1e-2.
"""
function shape_derivative(R, plus::SteadyCase, minus::SteadyCase, h, a=plus.fs.alpha)
    plus.n == minus.n == length(R.q) || throw(ArgumentError("shape_derivative: the changed meshes must have the size of the first ($(length(R.q)), $(plus.n), $(minus.n) unknowns)"))
    plus.vortex == minus.vortex == R.vortex || throw(ArgumentError("shape_derivative: the vortex in one of the cases only"))
    (rp, lp), (rm, lm) = map(C -> at_stations(C -> balances(C, Store(Float64, C), R.q, a), C, R.stations), (plus, minus)); dr = (rp .- rm)./2h
    Tuple((lp[i] - lm[i])/2h - dot(view(R.adjoint, :, i), dr) for i in 1:3)
end
end
