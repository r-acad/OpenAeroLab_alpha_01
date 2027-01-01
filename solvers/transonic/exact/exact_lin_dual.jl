# The exact Jacobian of exact_lin.jl's steady system G(q) = 0 by numbers that carry their derivatives (dual numbers) and the block colouring,
# as the hydrofoil solver's jacobian_dual (../../hydrofoil/cav_lin.jl). Exact to round-off, no step size. Included by exact_lin.jl, whose
# `jacobian` and `load_gradient` take the routes below; STAGE20_JAC=fd in the environment takes central differences instead.
#
# How:
# - The public kernels run unchanged on `Dv` (../../shared/linear/vector_dual.jl), a value and its six derivatives in one vector of the
#   processor. A "twin" of the solver holds every 2D array of KSol as Dv
#   (KSol's positional constructor; its scalars stay Float64) and such a copy of the MUSCL workspace (the geometry is shared);
#   it is refreshed from the Float64 solver at every use (`dual_twin`), so changes of the freestream, of the SA registration or
#   of the reconstruction weights (grad_variants.jl) carry over.
# - One method is added to the public module for the type: _gas_cs2 (it has Float32 and Float64 methods only).
# - Generic twins of the tool's own Float64-only pieces: the eddy-viscosity loops, the vortex row's C_L (loads_ka converts to
#   Float64; `face_loads_g` has its arithmetic), and the vortex column: Gamma is the Float64 scalar s.gam, so `applybc_gam!`
#   repeats applyBC_ka!'s free-air sequence with a dual Gamma passed to the far-field kernel, and the flux balances then call
#   the public residual body directly.
# - Each colour of radius r is one residual evaluation (the NV unknowns of every cell of the colour at once). Any
#   derivative found in a row outside the colour's affected-cell lists is counted (a missing coupling of the pattern,
#   the kind found at the trailing edge on 20 Nov) and reported.
# - A term with a kink (a limiter, |vorticity|) has the slope of the side the flow is on, where a central difference may take a mean of the two.
# AFT jobs (7 unknowns) are not supported: exact_lin.jl takes differences there.
isdefined(Main, :Dv) || include(joinpath(@__DIR__, "..", "..", "shared", "linear", "vector_dual.jl"))
M._gas_cs2(::Type{Dv}) = M._gas_cs2(Float64)
_val(a::Dv) = val(a); _val(a::Real) = a
_seed(v::Float64, k::Int) = Dv(v, ntuple(m -> m == k ? 1.0 : 0.0, Val(6)))

# ---- the twin ------------------------------------------------------------------------------------------------------------
const _TWIN = WeakKeyDict{Any,Any}()

function _make_twin(L::Lin)
    D = Dv; s = L.s; T = typeof(s); A2 = T.parameters[1]
    vals = [fieldtype(T, f) === A2 ? D.(getfield(s, f)) : getfield(s, f) for f in fieldnames(T)]
    sd = M.KSol{Matrix{D},T.parameters[2],T.parameters[3],T.parameters[4],T.parameters[5]}(vals...)
    w = M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[sd] = M.AirfoilMUSCLWorkspace(w.geometry, similar(w.states, D), similar(sd.dtf), similar(sd.dtf), w.limiter,
        w.smooth_coefficient, w.previous_recon)
    NI, NJ = s.NI, s.NJ
    Lin(sd, M.newton_sst_init(sd), ntuple(_ -> similar(sd.dtf), 8)..., fill!(similar(sd.dtf), zero(D)), L.nodes, zeros(D, NI, NJ),
        zeros(D, NI, NJ), Dict{Int,Any}(), L.cond, L.set, L.vortex, L.mach, L.alpha)
end

"Copy the Float64 solver of L into its twin: every 2D array (zero partials), every scalar and setting, the MUSCL and SA registrations."
function _sync_twin!(tw::Lin, L::Lin)
    s = L.s; sd = tw.s; T = typeof(s); A2 = T.parameters[1]
    for f in fieldnames(T)
        fieldtype(T, f) === A2 ? (getfield(sd, f) .= getfield(s, f)) : setfield!(sd, f, getfield(s, f))
    end
    w = M._AIRFOIL_MUSCL[s]; wd = M._AIRFOIL_MUSCL[sd]
    M._AIRFOIL_MUSCL[sd] = M.AirfoilMUSCLWorkspace(w.geometry, wd.states, wd.theta, wd.status, w.limiter, w.smooth_coefficient, w.previous_recon)
    if M.newton_sa_on(s)
        st = M._NEWTON_SA[s]; old = get(M._NEWTON_SA, sd, nothing)
        coef = old === nothing ? M.newton_sst_init(sd) : old.coef
        scal = old === nothing ? M.NewtonScalar(ntuple(_ -> similar(sd.dtf), 8)..., Int32[], 0) : old.scal
        M._NEWTON_SA[sd] = M.NewtonSAState(st.geo, coef, scal, st.nut_ratio, st.cb2, st.comp)
    else
        haskey(M._NEWTON_SA, sd) && delete!(M._NEWTON_SA, sd)
    end
    tw.vortex = L.vortex; tw.mach = L.mach; tw.alpha = L.alpha; tw.cond = L.cond; tw.set = L.set
    tw
end

"The dual twin of L, refreshed from L's solver (call setq!(L, x) first)."
function dual_twin(L::Lin)
    aft_on(L) && error("exact_lin_dual.jl: AFT jobs (7 unknowns) are not supported; SST and SA only")
    _sync_twin!(get!(() -> _make_twin(L), _TWIN, L), L)
end

# ---- the residual, generic in the element type -----------------------------------------------------------------------------
function _nut_loop_g!(nut, tk, tom, sf2, a1, g, NI, NJ, NIW, NIF)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            k = tk[i+g, j+g]; w = tom[i+g, j+g]
            wall = j <= 2 && NIW < i <= NIW + NIF
            nt = wall ? k / max(w, 1e-6) : a1 * k / LIMITER_MAX(a1 * w, sf2[i, j])
            nut[i+g, j+g] = min(nt, 0.15)
        end
    end
end
function _sa_nut_loop_g!(nut, tk, nuc, g, NI, NJ)
    Threads.@threads for j in 1:NJ
        @inbounds for i in 1:NI
            n = tk[i+g, j+g]; nut[i+g, j+g] = min(n * M._sa_fv1(n / nuc[i, j]), 0.15)
        end
    end
end

"applyBC_ka!'s sequence for the free-air C mesh (wall and wake cut, far field, corners, outlet) with the vortex strength `gam` passed to the far-field kernel (a dual for the vortex column)."
function applybc_gam!(s, gam)
    (s.outer_mode == Int32(0) && s.outlet_mode == Int32(0) && s.characteristic_i_outlet == Int32(0)) ||
        error("applybc_gam!: the free-air C mesh only (no channel, pressure outlet or characteristic i outlet)")
    b = s.backend; g, NI, NJ = Int32(s.g), Int32(s.NI), Int32(s.NJ)
    M._k_bc_wake_wall!(b)(s.rho, s.ux, s.uy, s.T, s.Sjx, s.Sjy, Int32(2), 0.0f0, 1.0f0, 1.0f0, 0.0f0,
        NI, Int32(s.NIW), Int32(s.NIF), g; ndrange=(s.NI, s.g))
    M._k_bc_farfield!(b)(s.rho, s.ux, s.uy, s.T, s.xc, s.yc, s.Sjx, s.Sjy, s.rho_inf, s.uxi, s.uyi, s.T_inf, gam, s.xv, s.yv, s.m2, s.beta,
        s.ca, s.sa, s.drot, s.pexc, s.ff_mix, s.ff_p_ref, s.ff_a2m, s.ff_Tmin, s.ff_Tmax, NI, NJ, g; ndrange=s.NI)
    M._k_bc_corners!(b)(s.rho, s.ux, s.uy, s.T, s.rho_inf, s.uxi, s.uyi, s.T_inf, NI, NJ, g; ndrange=(s.g, s.g))
    M._k_bc_outlet!(b)(s.rho, s.ux, s.uy, s.T, NI, NJ, g; ndrange=(s.NJ + 2s.g, s.g))
    nothing
end

"""Lift and drag coefficient of each wall face, generic in the element type (the arithmetic of loads_ka and `face_loads` for the
no-slip gas wall with the full viscous stress); face k reads its own first-row cell only."""
function face_loads_g(s)
    g = s.g; n = s.NIF; cs2 = Float64(M._gas_cs2(Float64)); E = eltype(s.rho)
    (s.cav == Int32(0) && s.fullvisc == Int32(1) && s.wallfun == 0 && s.nu_lam > 0) || error("face_loads_g: resolved no-slip gas wall only")
    cl = Vector{E}(undef, n); cd = Vector{E}(undef, n)
    q = 0.5 * Float64(s.rho_inf) * (Float64(s.uxi)^2 + Float64(s.uyi)^2); ca = Float64(s.ca); sa = Float64(s.sa)
    for (k, i) in enumerate(s.NIW+1:s.NIW+s.NIF)
        r = s.rho[i+g, g+1]; T = s.T[i+g, g+1]; u = s.ux[i+g, g+1]; v = s.uy[i+g, g+1]
        sx = Float64(s.Sjx1_h[i]); sy = Float64(s.Sjy1_h[i]); Sf = sqrt(sx^2 + sy^2); d1 = 0.5 * Float64(s.vol1_h[i]) / Sf + 1e-30
        pw = r * cs2 * T; fx = -pw * sx; fy = -pw * sy
        muw = s.air_sutherland != Int32(0) ? Float64(s.rho_inf) * Float64(s.nu_lam) * M._mufac(T, s.suth) * Sf / d1 :
              r * Float64(s.nu_lam) * Sf / d1 * M._mufac(T, s.suth)
        tx, ty = M._wall_stokes_traction(u, v, sx / Sf, sy / Sf, muw); fx += tx; fy += ty
        cl[k] = (fy * ca - fx * sa) / q; cd[k] = (fx * ca + fy * sa) / q
    end
    cl, cd
end

"""`residual!` generic in the element type of the solver (Float64 or the twin's duals). `gamd`: a vortex strength to use instead of
s.gam (the vortex column's dual seed); then the boundary sequence is `applybc_gam!`'s and the public residual body is called
directly. Rows 1 .. N-1 are the same arithmetic as `residual!`; the vortex row sums per-face lift coefficients (round-off apart)."""
function residual_g!(R, L::Lin; gamd=nothing)
    s = L.s; NI, NJ = s.NI, s.NJ; bk = s.backend
    bc!() = gamd === nothing ? M.applyBC_ka!(s, Int32(2)) : applybc_gam!(s, gamd)
    bc!(); M._newton_sst_bc!(s)                                       # the eddy viscosity (eddy_viscosity!)
    sa = is_sa(L)
    if sa
        sa_coeffs!(L); _sa_nut_loop_g!(s.nut, s.tk, L.c.sf2, s.g, NI, NJ)
    else
        sst_coeffs!(L); _nut_loop_g!(s.nut, s.tk, s.tom, L.c.sf2, M.SST_A1_F64, s.g, NI, NJ, s.NIW, s.NIF)
    end
    M._newton_sst_bc!(s)
    if gamd === nothing                                               # the flux balances (_raw_residual_ka!)
        M._raw_residual_ka!(s, Int32(2), Int32(1))
    else
        applybc_gam!(s, gamd)
        M._raw_residual_body_ka!(s, Int32(2), Int32(1), false, nothing; kinetic=nothing, inlet_present=nothing, pressure_slot=nothing,
            store_divergence=true)
    end
    sa ? sa_coeffs!(L) : sst_coeffs!(L)
    c = L.c; ni, nj, niw, nif, g = Int32(NI), Int32(NJ), Int32(s.NIW), Int32(s.NIF), Int32(s.g)
    system!(aW, aE, aS, aN, Dg, S, phi, far, isk) = M._k_newton_sst_system!(bk)(L.cW, L.cE, L.cS, L.cN, L.cP, L.rhs, aW, aE, aS, aN, Dg, S,
        phi, L.zero2, s.rho, s.T, s.wdist, eltype(L.cP)(far), Int32(isk), s.nu_lam, s.rho_inf, s.suth, s.air_sutherland, ni, nj, niw, nif, g;
        ndrange=(NI, NJ))
    ir = s.g+1:s.g+NI; jr = s.g+1:s.g+NJ
    copyto!(L.cellk, view(s.tk, ir, jr)); copyto!(L.cellw, view(s.tom, ir, jr))
    system!(c.akW, c.akE, c.akS, c.akN, c.dk, c.sk, s.tk, s.k_inf, 1)
    M._k_newton_scalar_residual!(bk)(L.rk, L.rhs, L.cellk, L.cW, L.cE, L.cS, L.cN, L.cP, ni, nj, niw, nif; ndrange=(NI, NJ))
    if sa
        L.rw .= Float64(s.w_inf) .- L.cellw
    else
        system!(c.awW, c.awE, c.awS, c.awN, c.dw, c.sw, s.tom, s.w_inf, 0)
        M._k_newton_scalar_residual!(bk)(L.rw, L.rhs, L.cellw, L.cW, L.cE, L.cS, L.cN, L.cP, ni, nj, niw, nif; ndrange=(NI, NJ))
    end
    _pack_loop!(reshape(view(R, 1:NV*NI*NJ), NV, NI, NJ), s.dc_r, s.dc_mx, s.dc_my, s.dc_e, L.rk, L.rw, NI, NJ)
    if L.vortex
        cl, _ = face_loads_g(s)
        R[end] = (gamd === nothing ? Float64(s.gam) : gamd) - 0.5 * hypot(Float64(s.uxi), Float64(s.uyi)) * sum(cl)
    end
    R
end

# ---- seeds and the assembly ------------------------------------------------------------------------------------------------
"Write the unknowns of `cells` (linear cell indices) into the twin's fields with partial v on unknown v (seed) or none."
function _seed_cells!(flds, cells, q, g, NI, on::Bool)
    @inbounds for p in cells
        i = (p - 1) % NI + 1; j = (p - 1) ÷ NI + 1
        for (v, A) in enumerate(flds)
            A[i+g, j+g] = on ? _seed(q[v, i, j], v) : Dv(q[v, i, j])
        end
    end
end

"The entries of the columns of `cells`, cell after cell, unknown after unknown, rows in rising order; `len[k+1]`: how many column k has, `at[k]`: the part and the place they are kept in."
function _extract_dual!(part, id, len, at, Rd::Vector{Dv}, cells, aff, covered, c)
    I, V = part; sizehint!(I, 60 * NV * length(cells)); sizehint!(V, 60 * NV * length(cells))
    @inbounds for p in cells, v in 1:NV
        k = v + NV * (p - 1); o = length(I); at[k] = (id, o)
        for qq in aff[p]
            covered[qq] = c
            for e in 1:NV
                row = e + NV * (qq - 1); d = deriv(Rd[row], v)
                d == 0 || (push!(I, row); push!(V, d))
            end
        end
        len[k+1] = length(I) - o
    end
end

"The columns one after another: column k from the part and place `at[k]`, and `last[k]`, if not zero, in the matrix's last row."
function _pack_columns(len, at, parts, last, N)
    rows = Vector{Int}(undef, len[end] - 1); vals = Vector{Float64}(undef, len[end] - 1)
    Threads.@threads for k in eachindex(at)
        id, o = at[k]; ri, rv = parts[id]; a = len[k]; b = len[k+1] - 1
        last[k] == 0 || (rows[b] = N; vals[b] = last[k]; b -= 1)
        copyto!(rows, a, ri, o + 1, b - a + 1); copyto!(vals, a, rv, o + 1, b - a + 1)
    end
    rows, vals
end

"Largest |derivative| in the cell rows `cells` that no seeded cell of colour c claims (zero for a complete pattern), and the row."
function _leak(Rd::Vector{Dv}, covered, c, cells)
    worst = 0.0; where = 0
    @inbounds for qq in cells
        covered[qq] == c && continue
        for row in NV*(qq-1)+1:NV*qq, v in 1:NV
            d = abs(deriv(Rd[row], v)); d > worst && (worst = d; where = row)
        end
    end
    worst, where
end

"""The Jacobian dG/dq at x as a sparse matrix, by dual numbers with the block colouring of radius `r` (`jacobian`'s pattern,
layout and return value; the step keywords of `jacobian` are accepted and ignored). One residual evaluation per colour,
one for the vortex column (a dual Gamma), the vortex row from `load_gradient_dual`. The returned info also holds
`leak`: the largest derivative found outside the colouring's pattern (0 when the pattern is complete) and its row."""
function jacobian_dual(L::Lin, x; r::Int=2, verbose::Bool=true, kwargs...)
    s = L.s; n = ncell(L); N = nunk(L); t0 = time()
    plan = colour_plan(L, r); aff = plan.aff::Vector{Vector{Int32}}
    setq!(L, x); tw = dual_twin(L); sd = tw.s; g = sd.g; NI = sd.NI; nt = Threads.nthreads()
    flds = unknown_fields(tw); q = reshape(view(x, 1:NV*n), NV, NI, sd.NJ)
    Rd = zeros(Dv, N); covered = zeros(Int32, n); len = zeros(Int, N + 1); at = Vector{NTuple{2,Int}}(undef, NV * n)
    parts = [(Int[], Float64[]) for _ in 1:nt*plan.ncol]; nres = 0; leak = 0.0; leakrow = 0
    share(v) = Iterators.partition(v, max(1, cld(length(v), nt)))
    for c in 1:plan.ncol
        cells = plan.cells[c]::Vector{Int32}; isempty(cells) && continue
        _seed_cells!(flds, cells, q, g, NI, true)
        residual_g!(Rd, tw); nres += 1
        foreach(wait, [Threads.@spawn(_extract_dual!(parts[$k], $k, len, at, Rd, $some, aff, covered, Int32($c))) for (k, some) in zip(nt*(c-1)+1:nt*c, share(cells))])
        for (lk, lr) in map(fetch, [Threads.@spawn(_leak(Rd, covered, Int32($c), $some)) for some in share(1:n)]); lk > leak && (leak = lk; leakrow = lr); end
        _seed_cells!(flds, cells, q, g, NI, false)
        verbose && c % 10 == 0 && (@printf("  colour %d/%d, %.0f s\n", c, plan.ncol, time() - t0); flush(stdout))
    end
    gcol = Int[]; gval = Float64[]; last = zeros(NV * n)                # the vortex: its column, and its row, the last entry of a column
    if L.vortex
        if x[N] == 0.0
            # the far-field kernel skips the vortex when Gamma is exactly 0, so a dual seed would see nothing: central difference
            hg = 1e-6 * 1e-3 * hypot(Float64(s.uxi), Float64(s.uyi)); Rp = zeros(N); Rm = zeros(N); xp = copy(x)
            xp[N] = hg; setq!(L, xp); residual!(Rp, L); xp[N] = -hg; setq!(L, xp); residual!(Rm, L); setq!(L, x); nres += 2
            for row in 1:N-1; d = Rp[row] - Rm[row]; d == 0 || (push!(gcol, row); push!(gval, d / (2hg))); end
            verbose && println("  vortex column by central difference (Gamma = 0)")
        else
            residual_g!(Rd, tw; gamd=_seed(x[N], 1)); nres += 1
            for row in 1:N-1; d = deriv(Rd[row], 1); d == 0 || (push!(gcol, row); push!(gval, d)); end
        end
        push!(gcol, N); push!(gval, 1.0); len[N+1] = length(gcol)
        gl, _ = load_gradient_dual(L, x); f = -0.5 * hypot(Float64(s.uxi), Float64(s.uyi)); nres += 1
        for k in 1:NV*n; last[k] = f * gl[k]; last[k] == 0 || (len[k+1] += 1); end
    end
    setq!(L, x)
    len[1] = 1; cumsum!(len, len); rows, vals = _pack_columns(len, at, parts, last, N)
    L.vortex && (copyto!(rows, len[N], gcol, 1, length(gcol)); copyto!(vals, len[N], gval, 1, length(gval)))
    J = SparseMatrixCSC(N, N, len, rows, vals)
    # a square root or a quotient at an exact zero of the discrete residual (e.g. a strain magnitude of exactly 0) gives a
    # non-finite derivative; refused rather than passed to the factorisation
    if !all(isfinite, vals)
        I, Jc, V = findnz(J); bad = findall(!isfinite, V)
        error(@sprintf("jacobian_dual: %d non-finite derivatives; the first at row %d (equation %d of cell %d), column %d",
            length(bad), I[bad[1]], (I[bad[1]] - 1) % NV + 1, (I[bad[1]] - 1) ÷ NV + 1, Jc[bad[1]]))
    end
    verbose && @printf("Jacobian (dual numbers): %d unknowns, %d nonzeros (%.1f per row), %d colours, %d residual evaluations, %.0f s; largest derivative outside the pattern %.2e\n",
        N, nnz(J), nnz(J) / N, plan.ncol, nres, time() - t0, leak)
    J, (; ncol=plan.ncol, nres, seconds=time() - t0, leak, leakrow)
end

"""Gradient of (C_L, C_D) with respect to the unknowns by dual numbers (`load_gradient`'s layout): every first-row wall cell is
seeded at once (rho, u, v, T on partials 1-4), each wall face reading its own cell only."""
function load_gradient_dual(L::Lin, x; kwargs...)
    s = L.s; N = nunk(L); setq!(L, x); tw = dual_twin(L); sd = tw.s; g = sd.g
    flds = (sd.rho, sd.ux, sd.uy, sd.T); wall = sd.NIW+1:sd.NIW+sd.NIF
    for (v, A) in enumerate(flds), i in wall; A[i+g, 1+g] = _seed(_val(A[i+g, 1+g]), v); end
    cl, cd = face_loads_g(sd)
    gl = zeros(N); gd = zeros(N)
    for (k, i) in enumerate(wall), v in 1:4
        row = v + NV * (i - 1)                                         # cell (i, 1)
        gl[row] = deriv(cl[k], v); gd[row] = deriv(cd[k], v)
    end
    for (v, A) in enumerate(flds), i in wall; A[i+g, 1+g] = Dv(_val(A[i+g, 1+g])); end
    gl, gd
end

"The exact directional derivative G'(x) v by one dual evaluation (Gamma's component included through a dual Gamma)."
function dual_directional(L::Lin, x, v)
    s = L.s; n = ncell(L); N = nunk(L); setq!(L, x); tw = dual_twin(L); sd = tw.s; g = sd.g
    q = reshape(view(x, 1:NV*n), NV, s.NI, s.NJ); dq = reshape(view(v, 1:NV*n), NV, s.NI, s.NJ)
    one1(a, d) = Dv(a, (d, 0.0, 0.0, 0.0, 0.0, 0.0))
    for (k, A) in enumerate(unknown_fields(tw)), j in 1:s.NJ, i in 1:s.NI; A[i+g, j+g] = one1(q[k, i, j], dq[k, i, j]); end
    Rd = zeros(Dv, N)
    L.vortex ? residual_g!(Rd, tw; gamd=one1(x[N], v[N])) : residual_g!(Rd, tw)
    setq!(L, x)
    [deriv(a, 1) for a in Rd]
end
