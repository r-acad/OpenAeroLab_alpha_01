# =====================================================================================================================
# linsolve_recycle.jl -- FGMRES that keeps, from one solve to the next and across its restarts, the few search directions its preconditioner
# reduces worst (24 Dec 2026; opt-in: a run has them only when attach_recycle! was called on its work space).
#
# WHY. Late in a steady run the residual that is left lies in a few patterns the SIMPLEC preconditioner hardly reduces, and they are nearly the same
# from one pseudo-step to the next: every solve finds them again. A restart forgets them as well.
# WHAT. After a cycle, A Z = V H with V orthonormal: the right singular vectors y of H with the smallest singular values give the
# directions u = Z y that A maps to the least (relative to the preconditioner). The next cycle, of this solve or the next, takes them
# as its first search directions; each costs an application of A and no preconditioner. FGMRES admits any search direction, so
# the solution and its true residual are what they are without them (Parks et al. 2006 and Giraud et al. 2010 are the relatives of this).
# =====================================================================================================================
mutable struct RecycleSpace{A}
    U::A; q::Int; n::Int; H::Matrix{Float64}; used::Int
end
"Keep up to `q` directions for the solves of `w`."
function attach_recycle!(w, m::PBMesh, cfg, q::Integer)
    1 <= q <= cfg.cpl_restart ÷ 2 || throw(ArgumentError("attach_recycle!: 1 <= q <= half the restart length (got $q)"))
    cw = w.cpl === nothing ? (w.cpl = CoupledWork(m, w, cfg)) : w.cpl
    _w7(cw)[:recycle] = RecycleSpace(similar(cw.Zb, cw.N, Int(q)), Int(q), 0, zeros(cw.restart + 1, cw.restart), 0)
end
detach_recycle!(w) = (w.cpl === nothing || w.cpl.w7 === nothing || delete!(w.cpl.w7, :recycle); nothing)
_recycle(cw::CoupledWork) = cw.w7 === nothing ? nothing : get(cw.w7, :recycle, nothing)

"u[:, k] = Z[:, 1:jl] Y[:, k] (one launch: a row at a time)."
@kernel function _k_rc_combine!(U, Z, Y, jl::Int32, q::Int32)
    t = @index(Global)
    @inbounds for k in Int32(1):q
        s = 0.0
        for i in Int32(1):jl; s += Z[t, i]*Y[i, k]; end
        U[t, k] = s
    end
end
"The directions kept after a cycle of `jl` iterations."
function _recycle_update!(rc::RecycleSpace, cw, jl::Integer, be)
    jl > rc.q || return
    F = svd(rc.H[1:jl+1, 1:jl]); all(isfinite, F.S) || (rc.n = 0; return)
    Y = F.V[:, jl:-1:jl-rc.q+1]; D = _dev(be, Matrix(Y))
    _launch!(_k_rc_combine!, be, cw.N, rc.U, cw.Zb, D, Int32(jl), Int32(rc.q)); pb_sync(be); rc.n = rc.q
end
