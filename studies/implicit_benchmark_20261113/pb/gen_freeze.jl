# One-off tool (private): writes proto/16_freeze.jl, a lab copy of the public cpl_freeze! with the SIMPLEC relaxation
# made per cell. Usage: julia gen_freeze.jl <public linsolve_coupled.jl> proto/16_freeze.jl
src=readlines(ARGS[1])
i0=findfirst(l->startswith(l,"function cpl_freeze!("),src)
i1=i0+findfirst(==("end"),src[i0+1:end])
body=src[i0:i1]
function swap!(body,old,new)
    k=findfirst(==(old),body);k===nothing&&error("line not found: "*old)
    body[k]=new
end
swap!(body,"    _launch!(_k_cpl_dpc_face!, be, m.nf, w.Df, w.a, w.at, m.vol, m.own, m.nei, m.fw, cfg.cpl_au)",
"""    kap = lab_kappa!(w, m, cfg)                       # LAB: per-cell relaxation (nothing: the public kernels)
    LAB_PCD[] != 0 ? _launch!(_k_lab_dvol_face!, be, m.nf, w.Df, m.vol, m.own, m.nei, m.fw) :   # LAB: the Schur operator is the geometric Laplacian
    kap === nothing ? _launch!(_k_cpl_dpc_face!, be, m.nf, w.Df, w.a, w.at, m.vol, m.own, m.nei, m.fw, cfg.cpl_au) :
                      _launch!(_k_lab_dpc_face!, be, m.nf, w.Df, w.a, w.at, m.vol, m.own, m.nei, m.fw, kap)""")
swap!(body,"    _launch!(_k_cpl_dpc_bface!, be, m.nb, w.Db, w.a, w.at, m.vol, bc.kind, m.bown, cfg.cpl_au)",
"""    LAB_PCD[] != 0 ? _launch!(_k_lab_dvol_bface!, be, m.nb, w.Db, m.vol, bc.kind, m.bown) :
    kap === nothing ? _launch!(_k_cpl_dpc_bface!, be, m.nb, w.Db, w.a, w.at, m.vol, bc.kind, m.bown, cfg.cpl_au) :
                      _launch!(_k_lab_dpc_bface!, be, m.nb, w.Db, w.a, w.at, m.vol, bc.kind, m.bown, kap)""")
swap!(body,"    _launch!(_k_cpl_cell_pc!, be, nc, cw.pdiag, cw.Dc, w.a, w.at, m.vol, cfg.cpl_au)",
"""    kap === nothing ? _launch!(_k_cpl_cell_pc!, be, nc, cw.pdiag, cw.Dc, w.a, w.at, m.vol, cfg.cpl_au) :
                      _launch!(_k_lab_cell_pc!, be, nc, cw.pdiag, cw.Dc, w.a, w.at, m.vol, kap)""")
head="""
# Prototype (private): cpl_freeze! of the public linsolve_coupled.jl (commit 9cdb9d2, lines $(i0)-$(i1)) copied verbatim
# with the three launches that use the SIMPLEC relaxation factor cpl_au replaced, marked LAB. The public preconditioner
# uses one factor everywhere: D = V/(a^t + kappa a), momentum diagonal a (1 + kappa), kappa = 1/au - 1. Here kappa is
# a per-cell blend by mechanism, kappa = (kc a_conv + kv a_diff)/a^s, a_conv the inflow coefficient (20_local_time.jl
# stores it), kv = 1/au - 1 as in the public code and kc = LAB_KAPPA_CONV. Measured before: convection-dominated cells
# want more relaxation than viscous ones. LAB_KAPPA_CONV = NaN (the default) is the public function.
# Replaces the public method IN THE LAB PROCESS ONLY. Regenerate if the public function changes.
const LAB_KAPPA_CONV=Ref(NaN)
# LAB_PCD != 0 (26_precond.jl): the Schur operator w.psys is assembled with D = 1 (the purely geometric integrated Laplacian L);
# the velocity correction D^c and the momentum diagonal keep the SIMPLEC form.
const LAB_PCD=Ref(0)
@kernel function _k_lab_dvol_face!(Df, vol, own, nei, fw)
    f = @index(Global)
    @inbounds Df[f] = 1.0
end
@kernel function _k_lab_dvol_bface!(Db, vol, bkind, bown)
    b = @index(Global)
    @inbounds Db[b] = is_pressure_bc(bkind[b]) ? 1.0 : 0.0
end
const LAB_KAPPA=IdDict{Any,Any}()
@kernel function _k_lab_kappa!(kap, ac, as_, kv::Float64, kc::Float64)
    c = @index(Global)
    @inbounds begin
        s = max(as_[c], 1e-300); a = min(ac[c], s)
        kap[c] = (kc*a + kv*(s - a))/s
    end
end
function lab_kappa!(w, m::PBMesh, cfg)
    isnan(LAB_KAPPA_CONV[]) && return nothing
    be = cfg.backend
    kap = get!(() -> KernelAbstractions.zeros(be, Float64, m.nc), LAB_KAPPA, w)
    _launch!(_k_lab_kappa!, be, m.nc, kap, lab_aconv(w, m, cfg), w.as_, 1/cfg.cpl_au - 1, LAB_KAPPA_CONV[])
    kap
end
@kernel function _k_lab_dpc_face!(Df, a, at, vol, own, nei, fw, kap)
    f = @index(Global)
    @inbounds begin
        P = own[f]; N = nei[f]; w = fw[f]; w1 = 1 - w
        Df[f] = (w*vol[P] + w1*vol[N])/((w*at[P] + w1*at[N]) + (w*kap[P]*a[P] + w1*kap[N]*a[N]))
    end
end
@kernel function _k_lab_dpc_bface!(Db, a, at, vol, bkind, bown, kap)
    b = @index(Global)
    @inbounds begin
        P = bown[b]
        Db[b] = is_pressure_bc(bkind[b]) ? vol[P]/(at[P] + kap[P]*a[P]) : 0.0
    end
end
@kernel function _k_lab_cell_pc!(pdiag, Dc, a, at, vol, kap)
    c = @index(Global)
    @inbounds begin
        pdiag[c] = a[c]*(1 + kap[c]); Dc[c] = vol[c]/(at[c] + kap[c]*a[c])
    end
end
"""
write(ARGS[2],lstrip(head)*"\n"*join(body,"\n")*"\n")
println("wrote ",ARGS[2],": ",length(body)," lines copied")
