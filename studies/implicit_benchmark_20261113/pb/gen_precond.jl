# One-off tool (private): writes proto/26_precond.jl, a lab copy of the public _cpl_precond_body! with a pressure
# convection-diffusion (PCD) form of the Schur step. Usage: julia gen_precond.jl <public linsolve_coupled.jl> proto/26_precond.jl
src=readlines(ARGS[1])
i0=findfirst(l->startswith(l,"function _cpl_precond_body!("),src)
i1=i0+findfirst(==("end"),src[i0+1:end])
body=src[i0:i1]
old="    pressure_gradients!(cw.gpx, cw.gpy, cw.ggx, cw.ggy, cw.pbl, zp, w, m, bc, cfg; correction=true)"
k=findfirst(==(old),body);k===nothing&&error("pressure gradient line not found")
ins="""    if LAB_PCD[] != 0                                 # LAB: z_p = A_p (L_V^-1 r), the PCD form of the Schur inverse
        # LAB_PCD = 2 (a sanity form): the diagonal only, z_p = a L_V^-1 r, i.e. SIMPLE with D = V/a
        LAB_PCD[] == 2 ? _launch!(_k_cpl_mul!, be, nc, cw.zw2, w.a, zp) :
        _launch!(_k_lab_ap!, be, nc, cw.zw2, zp, w.at, w.msx.upper, w.msx.lower, m.cface, m.own, m.nei, Int32(m.nf))
        _launch!(_k_cpl_div_by!, be, nc, zp, cw.zw2, m.vol)   # per unit volume: the operators above are cell integrals
    end"""
body=vcat(body[1:k-1],split(ins,'\n'),body[k:end])
old2="    _launch!(_k_cpl_vcorr!, be, nc, zu, zv, cw.Dc, cw.ggx, cw.ggy)"
k2=findfirst(==(old2),body);k2===nothing&&error("velocity correction line not found")
ins2="""    if LAB_PCD[] == 0
        _launch!(_k_cpl_vcorr!, be, nc, zu, zv, cw.Dc, cw.ggx, cw.ggy)
    elseif LAB_PCD[] == 2 || LAB_PCD[] == 3           # LAB: the diagonal correction consistent with D = V/a
        _launch!(_k_lab_vcorr_a!, be, nc, zu, zv, m.vol, w.a, cw.ggx, cw.ggy)
    else                                              # LAB: the pressure force through the momentum sweeps, du = -A~^-1 V grad dp
        _launch!(_k_lab_force!, be, nc, cw.Pu.rhs, cw.Pv.rhs, m.vol, cw.ggx, cw.ggy)
        fill!(cw.rw2, 0.0); fill!(cw.zw2, 0.0)
        for _ in 1:cfg.cpl_sweeps
            for (x, sys) in ((cw.rw2, cw.Pu), (cw.zw2, cw.Pv))
                line_gs_sweep!(x, sys, m, w.fj, w.rw, w.zw; backend=be)
                line_gs_sweep!(x, sys, m, w.fi, w.rw, w.zw; backend=be)
            end
        end
        _launch!(_k_cpl_axpy!, be, nc, zu, 1.0, cw.rw2); _launch!(_k_cpl_axpy!, be, nc, zv, 1.0, cw.zw2)
    end"""
body=vcat(body[1:k2-1],split(ins2,'\n'),body[k2+1:end])
head="""
# Prototype (private): _cpl_precond_body! of the public linsolve_coupled.jl (commit 9cdb9d2, lines $(i0)-$(i1)) copied
# verbatim with one insertion, marked LAB. The public Schur step solves S~ dp = r with S~ = div (V/(a^t + kappa a)) grad:
# the momentum inverse is taken as a diagonal, which fails where convection dominates (measured: the Krylov count is
# set by the convective ratio of near-isotropic cells). The PCD form assumes instead that the momentum operator
# commutes with the gradient. With F = A/V the momentum operator per unit volume and L the integrated Laplacian
# (D = 1; 25_freeze.jl assembles w.psys and its hierarchy that way when LAB_PCD != 0): S = div F^-1 grad ~ L F_p^-1,
# so S^-1 r ~ F_p (L^-1 r) = (1/V) A_p (L^-1 r), A_p the momentum matrix acting on a cell scalar in difference form,
# A_p q = a^t q_P + sum_N a_N (q_P - q_N) (no wall terms). The division by V matters: volumes span nine decades.
# LAB_PCD = 0 (the default) is the public function. Replaces the public method IN THE LAB PROCESS ONLY.
# LAB_PCD modes: 1 the PCD pressure with the pressure force taken through the momentum sweeps; 2 a sanity form (the
# diagonal only: SIMPLE with D = V/a in both places); 3 the PCD pressure with the diagonal velocity correction V/a.
@kernel function _k_lab_vcorr_a!(du, dv, vol, a, ggx, ggy)
    c = @index(Global)
    @inbounds begin
        d = vol[c]/a[c]; du[c] -= d*ggx[c]; dv[c] -= d*ggy[c]
    end
end
@kernel function _k_lab_force!(fx, fy, vol, ggx, ggy)
    c = @index(Global)
    @inbounds begin
        fx[c] = -vol[c]*ggx[c]; fy[c] = -vol[c]*ggy[c]
    end
end
@kernel function _k_lab_ap!(y, q, at, up, lo, cface, own, nei, nf::Int32)
    c = @index(Global)
    @inbounds begin
        s = at[c]*q[c]
        for k in 1:4
            code = cface[k, c]
            if 0 < code <= nf
                s -= up[code]*(q[c] - q[nei[code]])
            elseif code < 0
                s -= lo[-code]*(q[c] - q[own[-code]])
            end
        end
        y[c] = s
    end
end
"""
write(ARGS[2],lstrip(head)*"\n"*join(body,"\n")*"\n")
println("wrote ",ARGS[2],": ",length(body)," lines")
