# =====================================================================================================================
# linsolve_coarse.jl -- a correction from the mesh's coarsening in the preconditioner of the coupled solve (24 Dec 2026; opt-in: a
# run has it only when one is attached to its work space, attach_coarse!; without one no line of the solve changes).
#
# WHY. Late in a steady run the residual that is left lies in a few patterns that the SIMPLEC block preconditioner hardly reduces: on
# 175,104 cells 90 iterations gave a factor of 40, and the count grows with the mesh. A coarser mesh reduces them cheaply.
# WHAT. The coupled system is formed once more on the mesh with every second node (coarsen_blocks), from the iterate averaged over
# each coarse cell's children (volume weights), its face fluxes the sums of the children's. In an application of the correction the
# residual (integrated over the cells) is summed over the children, the coarse system is given `its` FGMRES iterations with its
# own SIMPLEC preconditioner, and the result is interpolated linearly in the index space of each block, as in prolong_state!.
# `pattern` 0: every application is SIMPLEC, the correction, SIMPLEC, each on the residual the one before left. `pattern` p >= 2: the
# iterations take SIMPLEC, except iterations 2, 2 + p, 2 + 2p, ..., which take the correction alone; FGMRES combines them.
# FGMRES is flexible, so a preconditioner that changes from one iteration to the next is admitted.
# The pseudo-time of a coarse cell: its Courant ratios are half (convective) and a quarter (viscous) of the fine ones, so that the
# step is the fine cells' to within the averaging.
# =====================================================================================================================

"The coarser mesh's system, the maps between the meshes, the work vectors and the count of the iterations made there."
mutable struct CoarseCorrection{M,B,W,S,AI,AF,V}
    mesh::M; bc::B; work::W; state::S
    child::AI; from::AI; weight::AF; fchild::AI; bchild::AI
    r::V; z::V; y::V
    its::Int; pattern::Int; n::Int; count::Int
end

@kernel function _k_cc_restrict!(rc, r, child, nc::Int32, nf::Int32)
    t = @index(Global)
    @inbounds begin
        k = (t - 1) ÷ nc; C = t - k*nc; s = 0.0
        for q in 1:4
            c = child[q, C]; c > 0 && (s += r[c + k*nf])
        end
        rc[t] = s
    end
end
@kernel function _k_cc_mean!(A, a, vol, child)
    C = @index(Global)
    @inbounds begin
        s = 0.0; v = 0.0
        for q in 1:4
            c = child[q, C]; c > 0 && (s += vol[c]*a[c]; v += vol[c])
        end
        A[C] = s/v
    end
end
"The flux through a coarse face: the sum of its children's, with their sign (0: no child)."
@kernel function _k_cc_flux!(Fc, F, child)
    f = @index(Global)
    @inbounds begin
        s = 0.0
        for q in 1:2
            c = child[q, f]; c > 0 && (s += F[c]); c < 0 && (s -= F[-c])
        end
        Fc[f] = s
    end
end
@kernel function _k_cc_prolong!(z, e, from, weight, nf::Int32, nc::Int32)
    t = @index(Global)
    @inbounds begin
        k = (t - 1) ÷ nf; c = t - k*nf; s = 0.0
        for q in 1:4
            s += weight[q, c]*e[from[q, c] + k*nc]
        end
        z[t] += s
    end
end
@kernel function _k_cc_residual!(y, r, Ax)
    i = @index(Global)
    @inbounds y[i] = r[i] - Ax[i]
end

"The maps from `m` to its coarsening `mc` (host arrays): children of a coarse cell, the four coarse cells and weights of a fine one, children of a face."
function _coarse_maps(m::PBMesh, bc, mc::PBMesh, bcc, ri, rj, rs)
    blk = _host(m.cblk); ci = _host(m.ci); cj = _host(m.cj); par = zeros(Int32, m.nc); child = zeros(Int32, 4, mc.nc); n = zeros(Int, mc.nc)
    from = zeros(Int32, 4, m.nc); weight = zeros(4, m.nc); at(c, r) = r == 1 ? Float64(c) : (c + 0.5)/2
    for c in 1:m.nc
        b = Int(blk[c]); ni = mc.blk_ni[b+1]; nj = mc.blk_nj[b+1]; s = b == 0 ? rj : rs
        C = cell_index(mc, b, cld(Int(ci[c]), ri), cld(Int(cj[c]), s)); par[c] = C; n[C] += 1; child[n[C], C] = c
        x = at(ci[c], ri); y = at(cj[c], s); i0 = clamp(floor(Int, x), 1, max(ni - 1, 1)); j0 = clamp(floor(Int, y), 1, max(nj - 1, 1))
        i1 = min(i0 + 1, ni); j1 = min(j0 + 1, nj); tx = ni > 1 ? x - i0 : 0.0; ty = nj > 1 ? y - j0 : 0.0
        from[:, c] .= (cell_index(mc, b, i0, j0), cell_index(mc, b, i1, j0), cell_index(mc, b, i0, j1), cell_index(mc, b, i1, j1))
        weight[:, c] .= ((1 - tx)*(1 - ty), tx*(1 - ty), (1 - tx)*ty, tx*ty)
    end
    # faces: between the same two parents, or on the same boundary kind of the same parent; the nearest one when there are several
    nearest(L, x, y, X, Y) = L[argmin([(X[f] - x)^2 + (Y[f] - y)^2 for f in L])]
    own, nei, xf, yf = map(_host, (m.own, m.nei, m.xf, m.yf)); O, N, X, Y = map(_host, (mc.own, mc.nei, mc.xf, mc.yf))
    at2 = Dict{Tuple{Int32,Int32},Vector{Int}}(); for f in 1:mc.nf; push!(get!(at2, minmax(O[f], N[f]), Int[]), f); end
    fchild = zeros(Int32, 2, mc.nf); nfc = zeros(Int, mc.nf)
    for f in 1:m.nf
        a = par[own[f]]; b = par[nei[f]]; a == b && continue
        L = get(at2, minmax(a, b), nothing); L === nothing && continue                  # a flap's tip half a coarse face lower
        g = nearest(L, xf[f], yf[f], X, Y); nfc[g] < 2 || continue
        nfc[g] += 1; fchild[nfc[g], g] = O[g] == a ? f : -f
    end
    bown, bx, by, kind = map(_host, (m.bown, m.bxf, m.byf, bc.kind)); BO, BX, BY, K = map(_host, (mc.bown, mc.bxf, mc.byf, bcc.kind))
    at1 = Dict{Tuple{Int32,Int},Vector{Int}}(); for f in 1:mc.nb; push!(get!(at1, (BO[f], Int(K[f])), Int[]), f); end
    bchild = zeros(Int32, 2, mc.nb); nbc = zeros(Int, mc.nb)
    for f in 1:m.nb
        L = get(at1, (par[bown[f]], Int(kind[f])), nothing); L === nothing && continue
        g = nearest(L, bx[f], by[f], BX, BY); nbc[g] < 2 || continue
        nbc[g] += 1; bchild[nbc[g], g] = f
    end
    (; child, from, weight, fchild, bchild)
end

"""
    attach_coarse!(w, mesh, blocks, bc, cfg, fs; baffle=nothing, its=2, pattern=0) -> CoarseCorrection or nothing

Give the coupled solves on `mesh` the correction from its coarsening (`baffle`: the flap's BafflePlan); nothing when the mesh has no
coarsening to use (odd cell counts, a flap without its plan or on a column without a coarse node). `detach_coarse!(w)` takes it away.
"""
function attach_coarse!(w, m::PBMesh, b::CBlocks, bc::BCSet, cfg, fs::FreeStream; baffle=nothing, its::Integer=2, pattern::Integer=0)
    (its >= 1 && (pattern == 0 || pattern >= 2)) || throw(ArgumentError("attach_coarse!: its >= 1 and pattern 0 or >= 2 required (got $its, $pattern)"))
    be = cfg.backend; detach_coarse!(w)
    (iseven(b.NIW) && iseven(b.NIF) && iseven(b.NJ) && (isempty(_host(m.baffle)) || baffle !== nothing)) || return nothing
    bk, ri, rj, rs = coarsen_blocks(b); cuts = baffle === nothing ? nothing : collect(BaffleCut, baffle.cuts)
    cuts === nothing || all(c -> c.dir === :i && isodd(c.line), cuts) || return nothing
    mc = to_backend(be, build_faces(bk; backend=CPU(), baffle=cuts === nothing ? nothing : coarsen_cuts(cuts, ri, rj)))
    bcc = freeair_bcset(mc, fs; backend=be); T = _coarse_maps(m, bc, mc, bcc, ri, rj, rs); d(a) = _dev(be, a)
    cc = _coarse_config(cfg, its); wc = pbwork(mc, bcc, cc); wc.cpl = CoupledWork(mc, wc, cc); st = allocate_state(mc; backend=be)
    init_state!(st, mc, (x, y) -> (fs.U, 0.0, 0.0); rho_l=cfg.rho_l, backend=be)
    cw = w.cpl === nothing ? (w.cpl = CoupledWork(m, w, cfg)) : w.cpl
    _w7(cw)[:coarse] = CoarseCorrection(mc, bcc, wc, st, d(T.child), d(T.from), d(T.weight), d(T.fchild), d(T.bchild), similar(cw.dx), similar(cw.dx),
                                        similar(cw.dx), Int(its), Int(pattern), 0, 0)
end
detach_coarse!(w) = (w.cpl === nothing || w.cpl.w7 === nothing || delete!(w.cpl.w7, :coarse); nothing)
_coarse(cw::CoupledWork) = cw.w7 === nothing ? nothing : get(cw.w7, :coarse, nothing)

"The coarse system's settings: the fine one's, a pseudo-step of the same length, no limiter terms in the matrix, `its` iterations."
_coarse_config(cfg, its) = with_config(cfg; pseudo_ec=cfg.pseudo_ec/2, pseudo_ev=cfg.pseudo_ev/4, cpl_visc_newton=0.0, turb_mut=:frozen, turb_mut_base=:committed,
                                       cpl_restart=its, cpl_maxit=its, cpl_eta=1e-12, cpl_abs=0.0)

"Form the coarse system at the iterate (level 1 of `st`): after cpl_freeze! on the fine mesh. Returns false when it cannot be formed."
function coarse_freeze!(c::CoarseCorrection, st::PBState, m::PBMesh, bc, cfg, t_new::Real)
    be = cfg.backend; mc = c.mesh; s = c.state; cc = _coarse_config(cfg, c.its); c.n = 0
    for f in (:ux, :uy, :p, :rk, :rw)
        _launch!(_k_cc_mean!, be, mc.nc, lev(getfield(s, f), 1), lev(getfield(st, f), 1), m.vol, c.child)
    end
    _launch!(_k_cc_flux!, be, mc.nf, lev(s.F, 1), lev(st.F, 1), c.fchild); _launch!(_k_cc_flux!, be, mc.nb, lev(s.Fb, 1), lev(st.Fb, 1), c.bchild)
    pb_sync(be)
    for f in (:ux, :uy, :p, :rk, :rw, :F, :Fb); copyto!(lev(getfield(s, f), 2), lev(getfield(s, f), 1)); end
    s.dt = st.dt
    cfg.turbulence === :sst && (turb_update!(c.work, mc, s, c.bc, cc; level=1) || return false)
    isfinite(assemble_momentum!(c.work, mc, s, c.bc, cc, t_new)) || return false
    cpl_freeze!(c.work.cpl, c.work, mc, s, c.bc, cc, t_new, true)
    true
end

"z += the correction of the residual r (integrated over the cells) from the coarser mesh."
function _coarse_add!(z, r, c::CoarseCorrection, m::PBMesh, cfg)
    be = cfg.backend; wc = c.work; cw = wc.cpl; mc = c.mesh
    _launch!(_k_cc_restrict!, be, cw.N, cw.R, r, c.child, Int32(mc.nc), Int32(m.nc)); pb_sync(be)
    q = _cpl_fgmres!(cw, wc, mc, c.bc, _coarse_config(cfg, c.its), cpl_apply!, cpl_precond!, cpl_dot); c.count += q.iters
    _launch!(_k_cc_prolong!, be, length(z), z, cw.dx, c.from, c.weight, Int32(m.nc), Int32(mc.nc)); pb_sync(be)
    z
end

"z = M r with the correction (the header); r is FGMRES's cw.T2, which the captured graph of the SIMPLEC part reads."
function cpl_precond_coarse!(z, r, cw::CoupledWork, w, m::PBMesh, bc, cfg)
    be = cfg.backend; c = _coarse(cw); c.n += 1
    if c.pattern > 0
        mod(c.n - 2, c.pattern) == 0 || return cpl_precond!(z, r, cw, w, m, bc, cfg)
        fill!(z, 0.0); return _coarse_add!(z, r, c, m, cfg)
    end
    copyto!(c.r, r); cpl_precond!(z, r, cw, w, m, bc, cfg)
    cpl_apply!(cw.Y, z, cw, w, m, bc, cfg); _launch!(_k_cc_residual!, be, cw.N, c.z, c.r, cw.Y); pb_sync(be)
    _coarse_add!(z, c.z, c, m, cfg)
    cpl_apply!(cw.Y, z, cw, w, m, bc, cfg); _launch!(_k_cc_residual!, be, cw.N, cw.T2, c.r, cw.Y); pb_sync(be)
    cpl_precond!(c.y, cw.T2, cw, w, m, bc, cfg); _launch!(_k_cpl_axpy!, be, cw.N, z, 1.0, c.y); pb_sync(be)
    z
end
