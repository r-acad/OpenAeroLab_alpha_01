# The accelerated line sweeps of the k and omega solves.   edit_accel.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const D=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav")
code="""
# ---- the accelerated sweeps (PBConfig.turb_accel, the steady mode's; 23 Dec 2026) --------------------------------------------
@kernel function _k_kw_weight!(wt, x, dg, xref::Float64)
    c = @index(Global)
    @inbounds wt[c] = 1/(dg[c]*max(x[c], xref))
end
@kernel function _k_kw_scale!(r, wt)
    c = @index(Global)
    @inbounds r[c] *= wt[c]
end
"The sweep's correction d = x - xo and the change it makes to the residual, q = r - (the residual after it, given in q)."
@kernel function _k_kw_dir!(d, q, x, xo, r)
    c = @index(Global)
    @inbounds begin
        d[c] = x[c] - xo[c]; q[c] = r[c] - q[c]
    end
end
"x = xo + a d and r = r - a q; then d and q scaled by s."
@kernel function _k_kw_min!(x, r, d, q, xo, a::Float64, s::Float64)
    c = @index(Global)
    @inbounds begin
        x[c] = xo[c] + a*d[c]; r[c] -= a*q[c]; d[c] *= s; q[c] *= s
    end
end
"The corrections the accelerated sweeps combine (two vectors each; allocated by the first solve that needs them)."
const KW_ACCEL_WINDOW = 20
\"\"\"Go on with the line sweeps `sweep!` from x, each correction combined with the last KW_ACCEL_WINDOW ones so that the scaled residual is
least in the 2-norm (the truncated generalised conjugate residual method, the sweep as its preconditioner; scale: the stopping
rule's a_P max(x_P, xref) at the start). The plain sweeps need ever more passes as the mesh is refined: on 700,416 cells they missed
the goal after 200. Returns (sweeps, converged, final relative residual).\"\"\"
function _kw_accelerated!(x, sys::FaceSystem, m::PBMesh, T, xref, cfg, sweep!, goal, maxit)
    be = cfg.backend; n = m.nc; W = KW_ACCEL_WINDOW
    if T.accel === nothing
        z(s...) = KernelAbstractions.zeros(be, Float64, s...)
        T.accel = (D=z(n, W), Q=z(n, W), h=z(W), xo=z(n), r=z(n), wt=z(n))
    end
    A = T.accel; rr = Inf
    resid!(r) = (_launch!(_k_fs_resid!, be, n, r, sys.rhs, x, sys.diag, sys.upper, sys.lower, m.cface, m.own, m.nei, Int32(m.nf));
                 _launch!(_k_kw_scale!, be, n, r, A.wt))
    _launch!(_k_kw_weight!, be, n, A.wt, x, sys.diag, Float64(xref)); resid!(A.r)
    for s in 1:maxit
        j = mod1(s, W); d = view(A.D, :, j); q = view(A.Q, :, j)
        copyto!(A.xo, x); sweep!(x); resid!(q)
        _launch!(_k_kw_dir!, be, n, d, q, x, A.xo, A.r); pb_sync(be)
        for c in (1:j-1, j+1:min(s - 1, W))                    # against the other corrections in the window
            isempty(c) && continue
            h = view(A.h, c); Qc = view(A.Q, :, c)
            mul!(h, transpose(Qc), q); mul!(q, Qc, h, -1.0, 1.0); mul!(d, view(A.D, :, c), h, -1.0, 1.0)
        end
        nq = sqrt(pb_dot(q, q; backend=be))
        if isfinite(nq) && nq > 0                               # (0: the sweep changed nothing; x is its result)
            _launch!(_k_kw_min!, be, n, x, A.r, d, q, A.xo, pb_dot(A.r, q; backend=be)/nq^2, 1/nq)
        end
        rr = _relres(sys, x, m, T.res, xref; backend=be)
        (isfinite(rr) && nq > 0) || return (s, isfinite(rr) && rr <= goal, rr)
        rr <= goal && return (s, true, rr)
    end
    (maxit, false, rr)
end

"""
rep(joinpath(D,"assemble_komega.jl"),
"(kw_precision = :f32), else nothing\nend\n"=>"(kw_precision = :f32), else nothing\n    accel::Any                # the accelerated sweeps' corrections (turb_accel), else nothing\nend\n",
"z(nc), z(nc), z(nc), z(nc), nothing)\nend\n"=>"z(nc), z(nc), z(nc), z(nc), nothing, nothing)\nend\n",
"\"\"\"Line Gauss-Seidel on one system from x (the families loaded here)"=>code*"\"\"\"Line Gauss-Seidel on one system from x (the families loaded here)",
"included); `retried` says so. Below the first budget the arithmetic is W1's, bit for bit.\"\"\""=>"included); `retried` says so; with cfg.turb_accel that continuation is the accelerated one. Below the first budget the arithmetic is\nW1's, bit for bit.\"\"\"",
"    for s in 1:4*cfg.turb_sweeps_max\n        if w7                              # (the PCR"=>"    sweep!(x) =\n        if w7                              # (the PCR",
"            line_gs_sweep!(x, sys, m, fi, T.rw, T.zw; backend=be)\n        end\n        rr = _relres"=>"            line_gs_sweep!(x, sys, m, fi, T.rw, T.zw; backend=be)\n        end\n    for s in 1:4*cfg.turb_sweeps_max\n        if cfg.turb_accel && s > cfg.turb_sweeps_max\n            n, ok, rr = _kw_accelerated!(x, sys, m, T, xref, cfg, sweep!, goal, 3*cfg.turb_sweeps_max)\n            return (cfg.turb_sweeps_max + n, ok, rr, true)\n        end\n        sweep!(x)\n        rr = _relres")
rep(joinpath(D,"pimple.jl"),"    turb_sweeps_max::Int = 50\n"=>"    turb_sweeps_max::Int = 50\n    turb_accel::Bool = false\n",
":turb_lin_rtol, :turb_sweeps_max, :turb_nonorth,\n    :turb_nonorth_split"=>":turb_lin_rtol, :turb_sweeps_max, :turb_accel, :turb_nonorth,\n    :turb_nonorth_split",
"# misses its goal is continued once for three times that budget more, counted, then the step is rejected :turb_linear_failed),\n"=>"# misses its goal is continued once for three times that budget more, counted, then the step is rejected :turb_linear_failed;\n# with `turb_accel`, the steady mode's, the continuation combines its sweeps' corrections: _kw_accelerated!),\n")
rep(joinpath(D,"steady_march.jl"),"turb_mut_base=:committed, turb_step_relax=opt.turb_relax)\n    goal_floor"=>"turb_mut_base=:committed, turb_step_relax=opt.turb_relax, turb_accel=true)\n    goal_floor")
rep(joinpath(D,"src","gpu_precompile_workload.jl"),"    _gpu_line_sizes(be)\n    PBCav.loads"=>"    _gpu_line_sizes(be); T = w.turb                                         # and the accelerated sweeps, which only large meshes need\n    PBCav._kw_accelerated!(T.k, T.ksys, m, T, T.kin, cfg, x -> PBCav.line_gs_sweep!(x, T.ksys, m, T.fjk, T.rw, T.zw, cfg.line_solver; backend=be), 0.0, 3)\n    PBCav.loads")
